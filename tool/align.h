#pragma once
#include "seeds.h"
#ifdef __AVX2__
#include <immintrin.h>
#endif

constexpr int width=48, halfband=width/2;
constexpr int gap=11, dropoff=105;
constexpr short neg=-18000;

#ifdef __AVX2__
using Vec=__m256i;
// Maxima including every preceding cell of a row, with the accumulated
// displacement already added to the scores. Two independent 8-cell scans
// followed by propagation between the halves.
inline Vec prefix(Vec v){
    // A 1024 point offset keeps zero padding below the drop-off range.
    v=_mm256_max_epi16(v,_mm256_slli_si256(v,2));
    v=_mm256_max_epi16(v,_mm256_slli_si256(v,4));
    v=_mm256_max_epi16(v,_mm256_slli_si256(v,8));
    auto edge=_mm256_permute2x128_si256(v,v,8);
    return _mm256_max_epi16(v,_mm256_shuffle_epi32(_mm256_shufflehi_epi16(edge,255),255));
}
inline Vec bcast_last(Vec v){
    return _mm256_shuffle_epi32(_mm256_shufflehi_epi16(_mm256_permute2x128_si256(v,v,17),255),255);
}
inline int row_max(Vec v){
    __m128i m=_mm_max_epi16(_mm256_castsi256_si128(v),_mm256_extracti128_si256(v,1));
    m=_mm_max_epi16(m,_mm_shuffle_epi32(m,78));
    m=_mm_max_epi16(m,_mm_shuffle_epi32(m,177));
    m=_mm_max_epi16(m,_mm_shufflelo_epi16(m,177));
    return (short)_mm_extract_epi16(m,0);
}
#endif

struct Extension { int score,x,y; };
inline Extension extend(const Strand& q,int q0,int nx,const Strand& t,int t0,int ny){
    // H is the best score and F is the costed vertical move for the
    // following row. Begin at the seed. Gaps cost 11 plus one per extra site.
    alignas(64) short hh[2][width*2],ff[2][width*2];
    if(nx<=0 || ny<=0) return {0,0,0};
    for(int r=0;r<2;r++){
        fill_n(hh[r],2*width,neg);
        fill_n(ff[r],2*width,neg);
    }
    int prevlo=-halfband+1;
    for(int j=0;j<halfband+1;j++){
        int k=halfband+j-prevlo;
        hh[0][k]=j?1-gap-j:0;
        ff[0][k]=hh[0][k]-gap;
    }
    Extension best={0,0,0};
    int off=0, lo=prevlo+1;
    for(int x=1;x<=nx && lo<=ny;x++){
        int r=x&1,step=lo-prevlo;
        auto h=hh[r]+halfband,f=ff[r]+halfband;
        const auto d=hh[1-r]+halfband+step-1,g=ff[1-r]+halfband+step;
        const auto target=t.a.data()+pad+t0+lo,pen=t.b.data()+pad+t0+lo;
        int a=q.a[pad+q0+x], cost=q.b[pad+q0+x];
        int top=neg;
#ifdef __AVX2__
        __m128i low=_mm_load_si128((const __m128i*)subst[a]);
        __m128i diff=_mm_loadu_si128((const __m128i*)(subst[a]+16));
        // Entries 16..20 retain their scalar scores. Move 24..31 down.
        diff=_mm_srli_si128(diff,8);
        const Vec indices=_mm256_setr_epi16(1024,1025,1026,1027,1028,1029,1030,1031,
                                            1032,1033,1034,1035,1036,1037,1038,1039);
        Vec acc=_mm256_setzero_si256(), maximum=_mm256_set1_epi16(neg);
        for(int j=0;j<width;j+=16){
            auto y=_mm_loadu_si128((const __m128i*)(target+j));
            auto bias=_mm_add_epi8(_mm_loadu_si128((const __m128i*)(pen+j)),_mm_set1_epi8(cost));
            auto sub=_mm_add_epi8(_mm_shuffle_epi8(low,y),_mm_shuffle_epi8(diff,_mm_sub_epi8(y,_mm_set1_epi8(16))));
            Vec s=_mm256_cvtepi8_epi16(_mm_sub_epi8(sub,bias));
            Vec match=_mm256_add_epi16(_mm256_loadu_si256((const Vec*)(d+j)),s);
            Vec vert=_mm256_loadu_si256((const Vec*)(g+j));
            Vec b=_mm256_max_epi16(match,vert);
            Vec pos=_mm256_add_epi16(indices,_mm256_set1_epi16(j));
            Vec scan=_mm256_max_epi16(acc,prefix(_mm256_add_epi16(b,pos)));
            acc=bcast_last(scan);
            Vec horiz=_mm256_sub_epi16(scan,_mm256_add_epi16(pos,_mm256_set1_epi16(gap-1)));
            Vec result=_mm256_max_epi16(b,horiz);
            Vec below=_mm256_max_epi16(_mm256_sub_epi16(vert,_mm256_set1_epi16(1)),
                                       _mm256_sub_epi16(result,_mm256_set1_epi16(gap)));
            maximum=_mm256_max_epi16(maximum,result);
            _mm256_storeu_si256((Vec*)(h+j),result);
            _mm256_storeu_si256((Vec*)(f+j),below);
        }
        top=row_max(maximum);
#else
        int e=neg;
        for(int j=0;j<width;j++){
            int match=d[j]+subst[a][target[j]]-pen[j]-cost;
            int score=max({e,match,int(g[j])});
            e=max(e-1,score-gap);
            h[j]=score;
            f[j]=max(g[j]-1,score-gap);
            top=max(top,score);
        }
#endif
        if(top+off<best.score-dropoff) break;
        bool adjust=x%16==0;
        int shift=0;
        if(top+off>best.score || adjust){
            int j=0;
            while(j<width-1 && h[j]!=top) ++j;
            if(top+off>best.score) best={top+off,x,lo+j};
            if(adjust) shift=clamp(j-halfband+1,-12,12);
        }
        if(top>28000){
            for(int j=0;j<width;j++) {
                h[j]=max(-5000,h[j]-20000);
                f[j]=max(-5000,f[j]-20000);
            }
            off+=20000;
        }
        prevlo=lo;
        lo=max(1-halfband,lo+1+shift);
    }
    return best;
}

struct Edge {
    int i,j,score,ax,ay;
    float sim;
};
Edge align(int i,const Hsp& h){
    int j=h.target;
    int m=db[i].len(),l=db[j].len();
    auto& a=seq[i]; auto& b=seq[j];
    struct Segment {
        int bx,ex,by,ey,score;
        int lx()const{return ex-bx;}
        int ly()const{return ey-by;}
    };
    auto segment=[&](int x,int y){
        auto lft=extend(a.r,m-1-x,x,b.r,l-1-y,y);
        auto rgt=extend(a.f,x,m-1-x,b.f,y,l-1-y);
        int s=lft.score+rgt.score+subst[a.f.a[pad+x]][b.f.a[pad+y]]-a.f.b[pad+x]-b.f.b[pad+y];
        return Segment{x-lft.x,x+rgt.x+1,y-lft.y,y+rgt.y+1,s};
    };
    auto t=segment(h.x,h.y);
    int s=t.score,ax=t.lx(),ay=t.ly();
    if(h.raw2>=54 && ((h.x2<t.bx && h.y2<t.by) || (h.x2>=t.ex && h.y2>=t.ey))){
        auto z=segment(h.x2,h.y2);
        if(z.score>t.score) s=z.score,ax=z.lx(),ay=z.ly();
        if(z.bx<t.bx) swap(t,z);
        int gx=z.bx-t.ex,gy=z.by-t.ey;
        int overlap=max(0,-min(gx,gy));
        // Summing collinear local matches allows a long intervening
        // insertion, or a rapidly evolving linker, to interrupt the band.
        int comb=t.score+z.score-25-4*overlap-min(40,max(0,max(gx,gy))/12);
        if(comb>s && overlap<min(t.lx(),z.lx())/4){
            s=comb;
            ax=t.lx()+z.lx()-max(0,-gx);
            ay=t.ly()+z.ly()-max(0,-gy);
        }
    }
    float sim=s/sqrtf(float(a.self)*b.self);
    return {i,j,s,ax,ay,sim};
}
// Verify unobserved sides of promising triangles using a much shorter
// word, which would be too frequent in a database-wide search.
struct LocalLookup {
    static constexpr int alphabet=10, cells=alphabet*alphabet*alphabet;
    int cls[alen]={};
    int head[cells],count[cells];
    vector<int> prev;
    Scratch work;
    LocalLookup(){
        for(int i=0;i<20;i++) for(int j=0;j<alphabet;j++)
            if(in_set(i,classes[j])) cls[i]=j;
    }
    int key(const unsigned char* p){
        return cls[p[0]]*100+cls[p[1]]*10+cls[p[2]];
    }
    void index(int i){
        fill_n(head,cells,-1); fill_n(count,cells,0);
        prev.resize(db[i].len());
        for(int x=db[i].len()-3;x>=0;x--){
            int k=key(db[i].seq.data()+x);
            prev[x]=head[k];
            head[k]=x;
            ++count[k];
        }
    }
    Hsp search_pair(int i,int j){
        work.found.clear();
        for(int y=0;y<=db[j].len()-3;y++){
            int k=key(db[j].seq.data()+y);
            if(count[k]>12) continue;
            for(int x=head[k];x>=0;x=prev[x])
                seed_pair(j,y,i,x,3,30,work);
        }
        if(work.found.empty()) return {j,0,0,0};
        work.hit[i]=-1;
        auto h=work.found.front();
        swap(h.x,h.y);
        swap(h.x2,h.y2);
        h.target=j;
        return h;
    }
};

void verify(vector<vector<Edge>>& edges){
    using Near=pair<float,int>;
    vector<vector<Near>> neighbors(n);
    for(auto& row:edges) for(auto& e:row){
        if(e.score<79 || e.sim<.047f) continue;
        neighbors[e.i].push_back({e.sim,e.j});
        neighbors[e.j].push_back({e.sim,e.i});
    }
    int breadth=clamp(2*species,12,40);
    #pragma omp parallel for schedule(dynamic,32)
    for(int i=0;i<n;i++){
        auto& v=neighbors[i];
        if((int)v.size()>breadth){
            nth_element(v.begin(),v.begin()+breadth,v.end(),greater<Near>());
            v.resize(breadth);
        }
        sort(v.begin(),v.end(),greater<Near>());
    }
    #pragma omp parallel
    {
        LocalLookup lookup;
        vector<Near> tasks;
        vector<float> best(n);
        vector<int> touched;
        #pragma omp for schedule(dynamic,8)
        for(int i=0;i<n;i++){
            if(neighbors[i].empty()) continue;
            auto& row=edges[i];
            tasks.clear(); touched.clear();
            int scanned=0;
            for(auto [s,j]:neighbors[i]){
                if(++scanned>10) break;
                for(auto [t,k]:neighbors[j]){
                    if(k>=i || max(s,t)<.17f) continue;
                    if(best[k]==0) touched.push_back(k);
                    best[k]=max(best[k],s*t);
                }
            }
            for(int k:touched){
                auto it=lower_bound(row.begin(),row.end(),k,[](const Edge& e,int key){return e.j<key;});
                if(it==row.end() || it->j!=k) tasks.emplace_back(best[k],k);
                best[k]=0;
            }
            if(tasks.empty()) continue;
            sort(tasks.begin(),tasks.end(),greater<Near>());
            if((int)tasks.size()>breadth) tasks.resize(breadth);
            lookup.index(i);
            for(auto [prior,j]:tasks){
                auto h=lookup.search_pair(i,j);
                if(!h.raw) continue;
                Edge e=align(i,h);
                if(e.score>=65) row.push_back(e);
            }
        }
    }
}

vector<Edge> compare_all(vector<vector<Hsp>> seeds){
    vector<vector<Edge>> result(n);
    #pragma omp parallel for schedule(dynamic,1)
    for(int i=0;i<n;i++){
        for(auto& h:seeds[i]){
            Edge e=align(i,h);
            if(e.score>=50) result[i].push_back(e);
        }
        vector<Hsp>().swap(seeds[i]);
    }
    verify(result);
    // Only self scores are needed once the alignments are complete.
    for(auto& x:seq){ x.f=Strand{}; x.r=Strand{}; }
    size_t count=0;
    for(auto& v:result) count+=v.size();
    vector<Edge> edges;
    edges.reserve(count);
    for(auto& v:result){
        edges.insert(edges.end(),v.begin(),v.end());
        vector<Edge>().swap(v);
    }
    return edges;
}
