#pragma once
#include "input.h"

// Each direction of a sequence is padded so a band can run past the end.
// The high half of each row stores differences for a two-lookup SIMD sum.
constexpr int pad = 96;
constexpr int alen = 21;
struct Strand {
    bytevec a, b;  // Residue code and local composition penalty
};
struct Seq {
    Strand f,r;
    int self;
};
vector<Seq> seq;
alignas(32) signed char subst[alen][32];
constexpr const char* classes[]={"AST","C","DE","FWY","G","H","ILMV","KR","NQ","P"};
inline bool in_set(int a,const char *set){return strchr(set,letters[a])!=nullptr;}
void prepare(){
    // Construct scores using broad physicochemical classes, with identity
    // bonuses depending on how common the residue is in this input.
    double freq[alen]={};
    for(auto& p:db) for(auto c:p.seq) ++freq[c];
    for(auto& f:freq) f=(f+100)/(residues+100*alen);
    for(int a=0;a<alen;a++) for(int b=0;b<alen;b++){
        int v=-3;
        for(auto s:{"AGSTPN","DEQNKRH","ILMVAFYCW","GSDN","HFWY"})
            if(in_set(a,s)&&in_set(b,s)) v=-1;
        for(auto s:{"AST","NQDE","QKR","HY","ILMV","FYWL","SG","HN"})
            if(in_set(a,s)&&in_set(b,s)) v=1;
        for(auto s:{"IV","IL","VL","DE","RK","FY","ST","LM","DN","QE"})
            if(in_set(a,s)&&in_set(b,s)) v=2;
        if(a==b) v=clamp(int(lround(3.0*log(0.34/freq[a]))),4,9);
        if(a==unknown||b==unknown) v=-3;
        subst[a][b]=v;
    }
    seq.resize(n);
    #pragma omp parallel for schedule(static)
    for(int i=0;i<n;i++){
        Seq& x=seq[i];
        int size=db[i].len();
        x.f.a.assign(size+pad*2,unknown);
        x.f.b.assign(size+pad*2,70);
        const bytevec& s=db[i].seq;
        // Exclude the residue at j itself from the local counts.
        int count[alen]={},lo=0,hi=0;
        for(int j=0;j<size;j++){
            int c=s[j];
            while(hi<min(j+18,size)) count[s[hi++]]++;
            while(lo<j-17) count[s[lo++]]--;
            double expct=(hi-lo-1)*freq[c];
            double excess=(count[c]-1-expct)/(1.3+expct);
            int bias=clamp(int(floor(1.37*log1p(max(0.0,excess))+0.05)),0,5);
            if(c==unknown) bias=3;
            x.f.a[pad+j]=c;
            x.f.b[pad+j]=bias;
        }
        x.r.a.assign(x.f.a.rbegin(),x.f.a.rend());
        x.r.b.assign(x.f.b.rbegin(),x.f.b.rend());
    }
}
