#pragma once
#include "score.h"
#include <cstdint>
#include <memory>

// Index spaced words. A posting caches part of the neighborhood so that
// very frequent chance matches can be rejected before sequence access.
struct Occ {
    int id, pos;
    uint64_t context;
};
struct Index {
    int k, space, span;
    int offset[8],symbol[alen],flank[alen];
    int cutoff,required;
    vector<unsigned> start;
    unique_ptr<Occ[]> occ;
    static constexpr unsigned skip=~0u;
    static constexpr int shift=16, width=1<<shift;
    static constexpr uint64_t nibble=0x111111111111ULL;

    unsigned key(const Strand& s,int pos)const{
        const auto *c=s.a.data()+pad+pos;
        const auto *b=s.b.data()+pad+pos;
        unsigned w=0,bc=0;
        for(int j=0;j<k;j++){
            int p=offset[j];
            w=w*14+symbol[c[p]];
            bc+=b[p];
        }
        return bc>unsigned(k/2)?skip:w;
    }
    uint64_t context(const Strand& s,int pos)const{
        const auto *c=s.a.data()+pad+pos;
        uint64_t ctx=0;
        for(int j=-6;j<0;j++) ctx=ctx*16+flank[c[j]];
        for(int j=0;j<6;j++) ctx=ctx*16+flank[c[span+j]];
        return ctx;
    }
    static inline int common(uint64_t x,uint64_t y){
        uint64_t z=x^y;
        z|=z>>2;
        z|=z>>1;
        return __builtin_popcountll((~z)&nibble);
    }
    Index(int pattern,int length,int minimum,int matches,const vector<char>& subset)
       :k(length),cutoff(minimum),required(matches){
        const char* alph[2][14]={
            {"A","C","DE","FY","G","H","ILV","KR","M","N","P","Q","ST","W"},
            {"A","C","D","EQ","FWY","G","H","ILM","KR","N","P","S","T","V"}
        };
        for(int i=0;i<alen;i++){
            symbol[i]=0; flank[i]=15;
            for(int j=0;j<14;j++) if(in_set(i,alph[pattern][j])) symbol[i]=j;
            for(int j=0;j<10;j++) if(in_set(i,classes[j])) flank[i]=j;
        }
        const int masks[2][8]={{0,1,3,5,7,8,10,12},{0,2,3,4,6,9,11,12}};
        copy_n(masks[pattern],k,offset);
        span=offset[k-1]+1;
        space=1;
        for(int i=0;i<k;i++) space*=14;
        build(subset);
    }
    void build(const vector<char>& subset){
        // Separate buckets by high digits, then counting-sort low digits.
        // A contiguous protein range per worker keeps the final order fixed.
        int nb=(space+width-1)/width, nt=omp_get_max_threads();
        vector<vector<vector<Occ>>> bins(nt,vector<vector<Occ>>(nb));
        #pragma omp parallel
        {
            auto& local=bins[omp_get_thread_num()];
            #pragma omp for schedule(static)
            for(int i=0;i<n;i++){
                if(!subset.empty() && !subset[i]) continue;
                auto& s=seq[i].f;
                for(int j=0;j<=db[i].len()-span;j++){
                    unsigned w=key(s,j);
                    if(w==skip) continue;
                    uint64_t ctx=(uint64_t(w)<<48);
                    if(required) ctx|=context(s,j);
                    local[w>>shift].push_back({i,j,ctx});
                }
            }
        }
        start.resize(space+1);
        size_t sites=0;
        for(auto& row:bins) for(auto& bin:row) sites+=bin.size();
        if(sites>=skip) throw runtime_error("Too many sites for the index");
        unsigned limit=clamp(12*int(sqrt(double(sites)/space))+species*4,96,1200);
        vector<unsigned> base(nb+1);
        #pragma omp parallel for schedule(dynamic)
        for(int b=0;b<nb;b++){
            auto ptr=start.data()+b*width;
            int keys=min(width,space-b*width);
            for(auto& worker:bins) for(auto& o:worker[b]) ++ptr[o.context>>48];
            unsigned total=0;
            for(int u=0;u<keys;u++){
                if(ptr[u]>limit) ptr[u]=skip;
                else total+=ptr[u];
            }
            base[b+1]=total;
        }
        partial_sum(base.begin(),base.end(),base.begin());
        occ.reset(new Occ[base.back()]);
        start[space]=base.back();
        #pragma omp parallel for schedule(dynamic)
        for(int b=0;b<nb;b++){
            unsigned total=base[b];
            auto ptr=start.data()+b*width;
            int keys=min(width,space-b*width);
            for(int u=0;u<keys;u++){
                if(ptr[u]!=skip) ptr[u]=(total+=ptr[u]);
            }
            for(int worker=nt-1;worker>=0;worker--){
                auto& bin=bins[worker][b];
                for(auto it=bin.rbegin();it!=bin.rend();++it){
                    unsigned& pos=ptr[it->context>>48];
                    if(pos!=skip) occ[--pos]=*it;
                }
                vector<Occ>().swap(bin);
            }
            total=base[b+1];
            for(int u=keys-1;u>=0;u--){
                if(ptr[u]==skip) ptr[u]=total;
                else total=ptr[u];
            }
        }
    }
};

struct Hsp {
    int target, x, y, raw;
    int x2=0,y2=0,raw2=0;
    // Retain one more displaced seed for discontinuous conservation.
    void offer(int a,int b,int score){
        if(score>raw){
            swap(x,a); swap(y,b); swap(raw,score);
            if((x2>x-42 || y2>y-42) && (x2<x+42 || y2<y+42)) raw2=0;
        }
        if(score>raw2 && ((a<x-42 && b<y-42)||(a>x+42 && b>y+42)))
            x2=a,y2=b,raw2=score;
    }
};
struct Diag {
    int query=-1, target=-1, d=0, end=0;
};
struct Scratch {
    vector<Diag> seen=vector<Diag>(8192);
    vector<int> hit=vector<int>(n,-1);
    vector<Hsp> found;
};

inline void seed_pair(int i, int x, int j, int y, int span,int cutoff,Scratch& work){
    const auto& u=seq[i].f;
    const auto& v=seq[j].f;
    int d=y-x;
    auto& z=work.seen[((j*2654435761u+d)*40503u)>>19];
    if(z.query==i && z.target==j && z.d==d && z.end>=x+span) return;

    const auto *a=u.a.data()+pad+x,*b=v.a.data()+pad+y;
    const auto *p=u.b.data()+pad+x,*q=v.b.data()+pad+y;
    auto score=[&](int t){return subst[a[t]][b[t]]-p[t]-q[t];};
    int mid=0;
    for(int k=0;k<span;++k) mid+=score(k);
    if(mid<6) return;
    int left=0,right=0,s=0,l=0,r=span;
    for(int k=span;s>=right-16;k++){
        s+=score(k);
        if(s>right) right=s,r=k+1;
    }
    z={i,j,d,x+r};
    s=0;
    for(int k=-1;s>=left-16;--k){
        s+=score(k);
        if(s>left) left=s,l=k;
    }
    int value=mid+left+right;
    if(value<cutoff) return;
    int& id=work.hit[j];
    if(id<0){
        id=work.found.size();
        work.found.push_back({j,0,0,0});
    }
    auto& h=work.found[id];
    if(value>h.raw || (value>=54 && value>h.raw2)) {
        // Anchor the gapped extension in a high-scoring short stretch.
        int start=l, best=-1000, win=0;
        for(int k=l;k<r;k++){
            win+=score(k);
            if(k>=l+9) win-=score(k-9);
            if(win>best) best=win,start=max(l,k-8);
        }
        int a0=min(start+4,r-1);
        h.offer(x+a0,y+a0,value);
    }
}

void search(const Index& idx,int i,Scratch& work,vector<Hsp>& output,const vector<char>& active){
    auto& s=seq[i].f;
    bool ordered=active.empty() || active[i];
    work.found.clear();
    for(int x=0;x<=db[i].len()-idx.span;x++){
        unsigned w=idx.key(s,x);
        if(w==Index::skip) continue;
        unsigned begin=idx.start[w],end=idx.start[w+1];
        if(end<=begin+unsigned(ordered)) continue;
        uint64_t ctx=idx.required?idx.context(s,x):0;
        for(unsigned k=begin;k<end;++k){
            auto [j,y,other]=idx.occ[k];
            if(ordered && j>=i) break;
            if(idx.required && Index::common(ctx,other)<idx.required) continue;
            seed_pair(i,x,j,y,idx.span,idx.cutoff,work);
        }
    }
    for(auto& h:work.found) work.hit[h.target]=-1;
    // Bound the work for extreme repeats, retaining the strongest anchors.
    auto limit=max(384,12*species);
    if(int(work.found.size())>limit){
        auto mid=work.found.begin()+limit;
        nth_element(work.found.begin(),mid,work.found.end(),[](const Hsp& a,const Hsp& b){
            if(a.raw!=b.raw) return a.raw>b.raw;
            return a.target<b.target;
        });
        work.found.erase(mid,work.found.end());
    }
    output.insert(output.end(),work.found.begin(),work.found.end());
}

// Learn substitution odds afresh on this input, from ungapped runs.
// Mix several path lengths to keep the scores useful for more distant
// pairs. A small prior supplies counts for less frequent amino acids.
void calibrate(const vector<vector<Hsp>>& seeds){
    constexpr int A=20;
    double joint[A][A]={}, mass[A]={};
    int samples=0;
    // Traverse a systematic sample across the entire archive, even if
    // the first few genomes alone contain many millions of sites.
    int stride=max(1,n/19);
    while(gcd(stride,n)!=1) ++stride;
    for(int step=0,i=0;step<n;step++,i=(i+stride)%n){
        int taken=0;
        if(samples>4000000) break;
        for(auto& h:seeds[i]){
            if(h.raw<90 || db[i].sp==db[h.target].sp) continue;
            auto& x=seq[i].f; auto& y=seq[h.target].f;
            auto a=x.a.data()+pad+h.x,b=y.a.data()+pad+h.y;
            auto p=x.b.data()+pad+h.x,q=y.b.data()+pad+h.y;
            auto extent=[&](int dir){
                int best=0,run=0,last=0;
                for(int k=dir;run>=best-16;k+=dir){
                    run+=subst[a[k]][b[k]]-p[k]-q[k];
                    if(run>best) best=run,last=k;
                }
                return last;
            };
            int l=extent(-1),r=extent(1);
            if(r-l<30) continue;
            int id=0;
            for(int k=l;k<=r;k++) id+=(a[k]==b[k]);
            if(id>0.76*(r-l+1)) continue;
            for(int k=l;k<=r;k++) if(a[k]<A && b[k]<A){
                joint[a[k]][b[k]]+=0.5;
                joint[b[k]][a[k]]+=0.5;
                ++samples;
            }
            if(++taken==5) break;
        }
    }
    double f[A]={};
    for(auto& p:db) for(auto a:p.seq) if(a<A) f[a]++;
    for(double& a:f) a=(a+100)/(residues+100*A);
    for(int a=0;a<A;++a) for(int b=0;b<A;++b){
        joint[a][b]+=14000*f[a]*f[b]*exp(.35*subst[a][b]);
        mass[a]+=joint[a][b];
    }
    double total=accumulate(mass,mass+A,0.0);
    // Joint for a longer path through the same reversible chain. Stop
    // at a uniform target identity so the raw score scale varies little.
    double current[A][A];
    memcpy(current,joint,sizeof current);
    for(int it=0;it<5;it++){
        double next[A][A]={},diag=0,d2=0;
        for(int a=0;a<A;a++){
            for(int b=0;b<A;b++) for(int k=0;k<A;k++)
                next[a][b]+=current[a][k]*joint[k][b]/mass[k];
            diag+=current[a][a]/total;
            d2+=next[a][a]/total;
        }
        double mix=clamp((diag-.335)/max(0.01,diag-d2),.0,1.0);
        for(int a=0;a<A;a++) for(int b=0;b<A;b++)
            current[a][b]+=(next[a][b]-current[a][b])*mix;
        if(mix<1) break;
    }
    for(int a=0;a<A;a++) for(int b=0;b<=a;b++){
        double odds=current[a][b]*total/(mass[a]*mass[b]);
        int v=lround(3.1*log(.93*odds+.07));
        subst[a][b]=subst[b][a]=clamp(v,a==b?4:-5,a==b?11:3);
    }
    for(int a=0;a<alen;a++) for(int b=16;b<alen;b++)
        subst[a][b+8]=subst[a][b]-subst[a][b-16];
    for(int i=0;i<n;i++){
        auto& x=seq[i]; x.self=0;
        for(int j=pad;j<pad+db[i].len();j++){
            int c=x.f.a[j];
            x.self+=max(1,subst[c][c]-2*x.f.b[j]);
        }
    }
}

void gather(const Index& idx,vector<vector<Hsp>>& seeds,const vector<char>& active){
    #pragma omp parallel
    {
        Scratch work;
        #pragma omp for schedule(dynamic,4)
        for(int i=0;i<n;i++) search(idx,i,work,seeds[i],active);
    }
}

vector<vector<Hsp>> candidates(){
    vector<vector<Hsp>> seeds(n);
    int k=residues<2400000?5:(residues<80000000?6:7);
    int minimum=k==5?39:44;
    int matches=residues<8000000?2:3;
    gather(Index(0,k,minimum,matches,{}),seeds,{});
    calibrate(seeds);
    // Count the number of other genomes with a strong first-pass match.
    // Search underrepresented queries again with a second word pattern.
    vector<vector<int>> seen(n);
    for(int i=0;i<n;i++) for(auto& h:seeds[i]){
        int j=h.target;
        if(h.raw>min(155,max(60,min(seq[i].self,seq[j].self)/6))){
            seen[i].push_back(db[j].sp);
            seen[j].push_back(db[i].sp);
        }
    }
    vector<char> active(n);
    size_t weak=0;
    for(int i=0;i<n;i++){
        auto& v=seen[i];
        v.push_back(db[i].sp);
        sort(v.begin(),v.end());
        int sp=unique(v.begin(),v.end())-v.begin();
        if(sp<species*.74 || v.size()==1){
            active[i]=1;
            weak+=db[i].len();
        }
    }
    vector<vector<int>>().swap(seen);
    if(weak){
        // Index only the underrepresented proteins for this pass.
        int k2=weak<24000000?5:(weak<130000000?6:7);
        int need=weak<1000000?2:(weak<8000000 || k2>=6?3:4);
        int threshold=weak<8000000?43:46;
        vector<vector<Hsp>> extra(n);
        gather(Index(k==k2?1:0,k2,threshold,need,active),extra,active);
        for(int i=0;i<n;i++){
            for(auto h:extra[i]){
                int j=h.target;
                if(j>i){
                    swap(h.x,h.y); swap(h.x2,h.y2);
                    h.target=i;
                    seeds[j].push_back(h);
                }else seeds[i].push_back(h);
            }
        }
    }
    #pragma omp parallel for schedule(dynamic,32)
    for(int i=0;i<n;i++){
        auto& v=seeds[i];
        sort(v.begin(),v.end(),[](auto& a,auto& b){
            if(a.target!=b.target) return a.target<b.target;
            if(a.raw!=b.raw) return a.raw>b.raw;
            return a.x<b.x || (a.x==b.x && a.y<b.y);
        });
        size_t kept=0;
        for(auto& h:v){
            if(!kept || v[kept-1].target!=h.target) v[kept++]=h;
            else {
                v[kept-1].offer(h.x,h.y,h.raw);
                v[kept-1].offer(h.x2,h.y2,h.raw2);
            }
        }
        v.resize(kept);
    }

    return seeds;
}
