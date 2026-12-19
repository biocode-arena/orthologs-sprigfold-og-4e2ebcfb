#pragma once
#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <functional>
#include <numeric>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
#include <omp.h>

using namespace std;
using bytevec = vector<unsigned char>;
constexpr char letters[] = "ACDEFGHIKLMNPQRSTVWYX";
constexpr int unknown = 20;
struct Protein {
    string id;
    int sp;
    bytevec seq;
    int len() const { return seq.size(); }
};
vector<Protein> db;
int species = 0, n = 0;
size_t residues = 0;

void fasta(const string& data){
    int lookup[256];
    fill_n(lookup,256,unknown);
    for(int i=0;i<20;i++) lookup[static_cast<unsigned char>(letters[i])]=lookup[tolower(letters[i])]=i;
    size_t before=db.size();
    for(size_t pos=0;pos<data.size();){
        size_t end=data.find('\n',pos);
        if(end==string::npos) end=data.size();
        if(data[pos]=='>'){
            size_t a=pos+1;
            while(a<end && isspace((unsigned char)data[a])) ++a;
            size_t b=a;
            while(b<end && !isspace((unsigned char)data[b])) ++b;
            if(b==a) throw runtime_error("Empty identifier");
            db.push_back({data.substr(a,b-a),species,{}});
        }else if(db.size()>before){
            auto& s=db.back().seq;
            if(s.empty()) s.reserve(end-pos);
            for(size_t k=pos;k<end;k++){
                unsigned char c=data[k];
                if(!isspace(c) && c!='-' && c!='.' && c!='*') s.push_back(lookup[c]);
            }
        }
        pos=end+1;
    }
    if(before==db.size()) throw runtime_error("No proteins in input member");
    ++species;
}
// Only the data of regular files is needed. Skip tar metadata records
// without creating any paths from member names.
void read_input(const string& path){
    ifstream in(path,ios::binary);
    if(!in) throw runtime_error("Cannot open archive");
    char h[512];
    while(in.read(h,sizeof(h)) && h[0]){
        size_t size=0;
        if(h[124]&128){
            for(int i=125;i<136;i++) size=size*256+(unsigned char)h[i];
        }else{
            for(int i=124;i<136;i++) if(h[i]>='0' && h[i]<='7') size=8*size+(h[i]-'0');
        }
        if(h[156]=='0' || h[156]==0){
            string data(size,'\0');
            if(!in.read(data.data(),size)) throw runtime_error("Truncated archive");
            fasta(data);
        }else in.seekg(size,ios::cur);
        in.seekg((512-size%512)%512,ios::cur);
    }
    n=db.size();
    if(!n) throw runtime_error("No proteomes");
    for(auto& p:db) residues+=p.len();
}
struct Groups {
    vector<int> parent;
    Groups():parent(n,-1) {}
    int root(int x){return parent[x]<0?x:parent[x]=root(parent[x]);}
    int merge(int a,int b){
        a=root(a); b=root(b);
        if(a==b) return a;
        if(parent[a]>parent[b]) swap(a,b);
        parent[a]+=parent[b]; parent[b]=a; return a;
    }
    void write(const string& path){
        ofstream out(path);
        out.exceptions(ios::badbit|ios::failbit);
        vector<int> label(n);
        int next=0;
        for(int i=0;i<n;i++){
            int r=root(i);
            if(!label[r]) label[r]=++next;
            out<<"OG"<<label[r]<<'\t'<<db[i].id<<'\n';
        }
        out.close();
    }
};
