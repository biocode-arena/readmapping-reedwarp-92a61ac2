#pragma once
#include "common.h"

struct Word {u32 key, pos;};
struct Entry {u32 pos; uint16_t tag, count;};
struct Seed {
    u32 pos, hash;
    const Entry* list;
    int n;
};

// A key is the same on both strands. Mixing is one-to-one over 32 bits.
inline u32 mix(u32 x){
    x^=x>>15;
    x*=0x915f77f5;
    x^=x>>16;
    x*=0x9e3779b1;
    return x^(x>>16);
}
struct Index {
    int k=15,w=7, shift=16;
    vector<Entry> data;
    vector<u32> bucket;
    template<class Emit> inline void scan(const char* s,int n,Emit emit) const {
        u32 f=0,r=0,mask=~0u>>(32-2*k);
        Word ring[32],m={~0u,0};
        int valid=0,last=-1,prev=-1;
        for(int i=0;i<n;++i){
            unsigned x=s[i];
            if(__builtin_expect(x=='N',0)){
                valid=0; m.key=~0u; last=-1; continue;
            }
            x=(x>>1)&3; // ACTG
            f=((f<<2)|x)&mask;
            r=(r>>2)|((x^2)<<(2*k-2));
            if(++valid<k) continue;
            Word now{mix(min(f,r)),u32(i-k+1)|(r<f?REV:0u)};
            ring[i&31]=now;
            if(now.key<=m.key){m=now;last=i;}
            else if(i-last>=w){
                m=now; last=i;
                for(int j=i-1;j>i-w;--j){
                    Word t=ring[j&31];
                    if(t.key<m.key){m=t;last=j;}
                }
            }
            if(valid>=k+w-1 && last!=prev) { emit(m); prev=last; }
        }
    }
    // Split by hash prefix first to keep all the scatter passes cache-local.
    void build(int threads) {
        constexpr int S=1024;
        int len=refg.bases.size();
        int chunks=threads*4;
        vector<array<vector<Word>,S>> part(chunks);
        #pragma omp parallel for schedule(static)
        for(int t=0;t<chunks;t++){
            int lo=(int64_t)len*t/chunks,hi=(int64_t)len*(t+1)/chunks;
            int a=max(0,lo-w),b=min(len,hi+k+w);
            for(auto& v:part[t]) v.reserve((hi-lo)*3/S/(w+1));
            scan(refg.at(a),b-a,[&](Word z){
                z.pos+=a;
                int p=z.pos&~REV;
                if(p>=lo && p<hi) part[t][z.key>>22].push_back(z);
            });
        }
        u32 base[S+1]={};
        for(int i=0;i<S;i++) {
            base[i+1]=base[i];
            for(auto& v:part) base[i+1]+=v[i].size();
        }
        while(shift>1 && (1ull<<(32-shift))*4<base[S]) --shift;
        data.resize(base[S]);
        bucket.resize((1ull<<(32-shift))+1);
        int width=1<<(22-shift);
        #pragma omp parallel for schedule(dynamic,4)
        for(int i=0;i<S;i++){
            u32* counts=bucket.data()+i*width;
            int n=base[i+1]-base[i];
            vector<Word> buf(n);
            for(auto& v:part) for(auto z:v[i]) counts[(z.key>>shift)&(width-1)]++;
            u32 sum=0;
            for(int j=0;j<width;j++){u32 c=counts[j];counts[j]=sum;sum+=c;}
            for(auto& v:part) for(auto z:v[i]) buf[counts[(z.key>>shift)&(width-1)]++]=z;
            int start=0;
            for(int j=0;j<width;j++){
                int end=counts[j];
                counts[j]=base[i]+start;
                if(end-start>1) sort(buf.begin()+start,buf.begin()+end,[](Word a,Word b){
                    return a.key!=b.key?a.key<b.key:(a.pos&~REV)<(b.pos&~REV);
                });
                for(int l=start,h;l<end;l=h) {
                    h=l+1;
                    while(h<end && buf[h].key==buf[l].key) ++h;
                    for(int q=l;q<h;++q)
                        data[base[i]+q]={buf[q].pos,uint16_t(buf[q].key),uint16_t(min(65535,h-q))};
                }
                start=end;
            }
        }
        bucket.back()=base[S];
    }
    void query(string_view seq,vector<Seed>& v) const {
        v.clear();
        if(data.empty()) return;
        scan(seq.data(),seq.size(),[&](Word a){
            __builtin_prefetch(bucket.data()+(a.key>>shift));
            v.push_back({a.pos,a.key,nullptr,0});
        });
        for(auto& z:v){
            int b=z.hash>>shift;
            z.list=data.data()+bucket[b];
            z.n=bucket[b+1]-bucket[b];
            __builtin_prefetch(z.list);
        }
        for(auto& z:v){
            auto e=z.list+z.n;
            auto p=z.list;
            while(p<e && p->tag!=uint16_t(z.hash)) p+=p->count;
            z.n=p<e?p->count:0;
            z.list=p;
        }
    }
} indexer;

inline u32 diagonal(u32 hit,u32 qpos,int n,int k) {
    u32 rc=(hit^qpos)&REV;
    int q=qpos&~REV;
    return ((hit&~REV)|rc)-(rc?n-k-q:q);
}
