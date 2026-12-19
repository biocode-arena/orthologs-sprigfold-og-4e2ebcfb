#pragma once
#include "align.h"

// Sparse bidirectional alignments and their support for orthology.
struct Link {
    int to;
    float sim, qual;
    float rel, back;  // Fractions of the best score to the corresponding genome
    float coverage;
};

struct Network {
    vector<vector<Link>> adj;
    vector<vector<float>> typical;
    float rootSim=.5f;

    float similarity(int a,int b)const{
        if(a==b) return 1;
        return typical.empty()?rootSim:typical[a][b];
    }

    explicit Network(vector<Edge> edges):adj(n){
        // Use the stronger of the two coverage fractions to allow truncation.
        // The noise estimate provides a soft length-dependent score floor.
        for(auto& e:edges){
            auto [a,b,score,x,y,s]=e;
            int m=db[a].len(),l=db[b].len();
            float cover=min(1.f,max(float(x)/m,float(y)/l));
            float noise=28.f+3.7f*logf(float(m)*l)+1.5f*max(0.f,logf(n/1000.f));
            if(score<.85f*noise || cover<.09f || s<.02f) continue;
            float qual=clamp((score/noise-.85f)/.48f,0.f,1.f)
                       *min(1.f,.33f+1.85f*s+.84f*cover);
            float sim=s*(.8f+.2f*cover);
            int u=adj[a].size(),v=adj[b].size();
            // Save reciprocal slots temporarily while finding best matches.
            adj[a].push_back({b,sim,qual,0,float(v),cover});
            adj[b].push_back({a,sim,qual,0,float(u),cover});
        }
        vector<Edge>().swap(edges);
        vector<float> best(species);
        for(int i=0;i<n;i++){
            auto value=[](const Link& l){return l.sim*(.7f+.3f*l.qual);};
            for(auto& l:adj[i]){
                float& b=best[db[l.to].sp];
                b=max(b,value(l));
            }
            for(auto& l:adj[i]) l.rel=value(l)/best[db[l.to].sp];
            for(auto& l:adj[i]) best[db[l.to].sp]=0;
        }
        for(int i=0;i<n;i++){
            for(auto& l:adj[i]) l.back=adj[l.to][int(l.back)].rel;
        }
        for(auto& a:adj) a.erase(remove_if(a.begin(),a.end(),[](auto& l){
            return max(l.rel,l.back)<.42f || l.qual<.10f;
        }),a.end());
        estimate();
    }

    // Typical reciprocal similarities between genomes set expectations
    // for divergence. Estimate a lower quantile as a proxy for the root.
    void estimate(){
        if(species>1024) return;
        vector<int> size(species);
        vector<vector<float>> pool(species*species);
        for(int i=0;i<n;i++){
            int a=db[i].sp;
            size[a]++;
            for(auto& l:adj[i]){
                int b=db[l.to].sp;
                if(a<b && l.rel>=.999f && l.back>=.999f && l.qual>.7f)
                    pool[a*species+b].push_back(l.sim);
            }
        }
        typical.assign(species,vector<float>(species,0));
        vector<float> values;
        for(int a=0;a<species;a++) for(int b=a+1;b<species;b++){
            auto& p=pool[a*species+b];
            if(p.empty()) continue;
            auto mid=p.begin()+p.size()/2;
            nth_element(p.begin(),mid,p.end());
            float depth=min(1.f,float(p.size()*2)/min(size[a],size[b]));
            float val=(*mid)*(.72f+.28f*depth);
            typical[a][b]=typical[b][a]=clamp(val,.08f,.99f);
            values.push_back(val);
        }
        if(!values.empty()){
            sort(values.begin(),values.end());
            rootSim=clamp(values[values.size()/5],.10f,.98f);
        }
        for(auto& row:typical) for(auto& t:row) if(t==0) t=rootSim;
    }
};

struct Evidence {
    float weight=0, peak=0, sum=0, maxSim=0;
    void add(float sim,float vote){
        weight+=vote;
        peak=max(peak,vote);
        sum+=vote*sim;
        maxSim=max(maxSim,sim);
    }
    float average()const{return sum/max(.0001f,weight);}
};

struct Contact {
    float qual=0;
    Evidence rb,outer,shared;
    float reverse=0,outerQual=0,aligned=0;
};

struct Block {
    vector<int> genes,taxa;
    float span=1;
};

struct Partition {
    Network& net;
    Groups groups;
    vector<Block> block;
    vector<int> label,partners;
    vector<int> marked;
    vector<Contact> data;
    vector<int> touched;

    explicit Partition(Network& graph):net(graph),block(n),label(n),partners(n),marked(species,-1),data(n){
        for(int i=0;i<n;i++){
            block[i].taxa={db[i].sp};
            block[i].genes={i};
            label[i]=i;
        }
    }
    int joined(int a,int b){
        int r=groups.merge(a,b),s=r==a?b:a;
        auto& x=block[r]; auto& y=block[s];
        for(auto i:y.genes) label[i]=r;
        x.genes.insert(x.genes.end(),y.genes.begin(),y.genes.end());
        x.span=min(x.span,y.span);
        for(auto i:x.taxa) for(auto j:y.taxa)
            x.span=min(x.span,net.similarity(i,j));
        vector<int> taxa;
        set_union(x.taxa.begin(),x.taxa.end(),y.taxa.begin(),y.taxa.end(),back_inserter(taxa));
        x.taxa.swap(taxa);
        y=Block{};
        return r;
    }
    // Reciprocal evidence from disjoint sets of genomes. For weak links,
    // require corroboration before allowing a merge.
    static float core(const Contact& c,int na,int nb){
        auto& v=c.rb;
        if(v.peak<.5f || v.weight<c.qual*.42f) return 0;
        if(v.weight<1.25f && v.maxSim<.075f) return 0;
        float area=float(na)*nb;
        if(v.weight<min(.24f*area,.32f*min(na,nb))) return 0;
        float density=min(1.f,v.weight/area);
        float fraction=v.weight/c.qual;
        float score=(.36f*v.maxSim+.64f*v.average());
        return score*(.55f+.45f*sqrtf(density))*sqrtf(fraction);
    }
    // Score an extra copy in block a using the shared taxa and the
    // possible outgroups present only in b. Compactness measures whether
    // the smaller block is confined to closely related genomes.
    float duplicate(const Contact& c,int a,int b,int overlap){
        auto& x=block[a]; auto& y=block[b];
        int nx=x.taxa.size(),ny=y.taxa.size();
        if(nx>ny) return 0;
        float root=net.rootSim;
        float compact=clamp((x.span-root)/(1.f-root),0.f,1.f);
        float unionSize=nx+ny-overlap;
        float repeated=overlap/unionSize;
        auto& w=c.shared;
        float within=.6f*w.average()+.4f*w.maxSim;
        // If neither side has an outgroup, require evidence for a recent
        // duplication based on the distribution of similarities in the panel.
        float recent=0;
        if(nx==overlap && compact>.42f && w.peak>.75f){
            float bar=max(.52f,root*.96f+.055f);
            if(within>bar && w.weight>.42f*c.qual)
                recent=within*.8f;
        }
        const auto& v=c.outer;
        if(v.peak<.48f || v.weight<.55f*c.outerQual || repeated>.82f) return recent;
        float area=float(nx)*(ny-overlap);
        if(v.weight<min(.25f*area,1.1f*nx) && v.peak<.98f) return recent;
        float agree=c.reverse/v.weight;
        float fraction=min(1.f,v.weight/area);
        float match=v.average();
        float cohesion=min(1.f,within/max(.04f,match));
        float breadth=c.aligned/v.weight;
        float support=agree+.20f*cohesion+.20f*fraction+.15f*compact+.24f*(breadth-.40f);
        if(support<.82f+.26f*repeated || (agree<.40f && v.weight<2.f)) return recent;
        if(compact<.18f && repeated>.48f && agree<.88f) return recent;
        return max(recent,(.65f*match+.35f*within)*(.35f+.65f*agree)*(.75f+.25f*fraction));
    }
    // Each sweep proposes one partner per group. Evidence is accumulated
    // over all edges crossing the two blocks.
    bool sweep(bool extras){
        fill(partners.begin(),partners.end(),-1);
        vector<float> strength(n);
        for(int a=0;a<n;a++){
            auto& x=block[a];
            if(x.genes.empty()) continue;
            for(int t:x.taxa) marked[t]=a;
            for(int i:x.genes) for(auto& l:net.adj[i]){
                int j=l.to,b=label[j];
                if(a==b) continue;
                auto& c=data[b];
                if(c.qual==0) touched.push_back(b);
                c.qual+=l.qual;
                int t=db[j].sp;
                if(marked[t]==a){
                    if(extras) c.shared.add(l.sim,l.qual);
                    continue;
                }
                if(extras){
                    float vote=l.qual*l.rel*l.rel*l.rel;
                    c.outer.add(l.sim,vote);
                    // Compare also on the scale of the shorter sequence
                    // if it is aligned almost end to end (possible fragment).
                    float ratio=max(1.f,float(seq[j].self)/seq[i].self);
                    float adjust=clamp((l.coverage-.65f)/.3f,0.f,1.f);
                    float back=l.back*(1+.62f*adjust*(sqrtf(ratio)-1));
                    c.reverse+=vote*min(1.f,back);
                    c.aligned+=vote*l.coverage;
                    c.outerQual+=l.qual;
                }else{
                    float base=net.similarity(db[i].sp,t);
                    float limit=.045f+.72f*base*base*base*base*base;
                    float rel=l.rel*l.back;
                    c.rb.add(l.sim,l.qual*rel*rel*min(1.f,l.sim/limit));
                }
            }
            for(int b:touched){
                auto& y=block[b];
                int overlap=0;
                for(int t:y.taxa) overlap+=marked[t]==a;
                float val=0;
                if(!extras && !overlap) val=core(data[b],x.taxa.size(),y.taxa.size());
                if(extras && overlap) val=duplicate(data[b],a,b,overlap);
                data[b]=Contact{};
                auto propose=[&](int p,int q){
                    if(val>strength[p] || (val==strength[p] && q<partners[p])){
                        strength[p]=val;
                        partners[p]=q;
                    }
                };
                if(val>0) propose(a,b),propose(b,a);
            }
            touched.clear();
        }
        bool changed=false;
        for(int a=0;a<n;a++){
            int b=partners[a];
            if(b>a && partners[b]==a){
                joined(a,b);
                changed=true;
            }
        }
        return changed;
    }
    void solve(){
        for(bool extras:{false,true}){
            for(int round=0;round<40;round++) if(!sweep(extras)) break;
        }
    }
};
