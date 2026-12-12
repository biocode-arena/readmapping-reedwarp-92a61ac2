#pragma once
#include "index.h"

// Score is the cost relative to a perfect match. Each row of the SIMD
// recurrence holds 16 consecutive diagonals. Use remaining score (255-cost)
// so zero can serve as both the out-of-band value and the saturation limit.
constexpr int MM=6, OPEN=9, BAND=7, MAXSHORT=384;
inline int hamming(const char* a,const char* b,int n) {
    int i=0, matches=0;
    for(;i+32<=n;i+=32){
        auto x=_mm256_loadu_si256((const __m256i*)(a+i));
        auto y=_mm256_loadu_si256((const __m256i*)(b+i));
        matches+=__builtin_popcount(_mm256_movemask_epi8(_mm256_cmpeq_epi8(x,y)));
    }
    if(i<n && n>=32){
        auto x=_mm256_loadu_si256((const __m256i*)(a+n-32));
        auto y=_mm256_loadu_si256((const __m256i*)(b+n-32));
        matches+=__builtin_popcount(u32(_mm256_movemask_epi8(_mm256_cmpeq_epi8(x,y)))>>(32-n+i));
    } else for(;i<n;i++) matches+=(a[i]==b[i]);
    return n-matches;
}
template<bool Trace>
int banded(const char* read,int n,int pos,Alignment* out=nullptr) {
    alignas(16) uint8_t matrix[Trace?MAXSHORT+1:1][16];
    const char* target=refg.at(pos-BAND);
    __m128i h=_mm_set1_epi8(-1),ins=_mm_setzero_si128();
    if(Trace) _mm_store_si128((__m128i*)matrix[0],h);
    auto one=_mm_set1_epi8(1), open=_mm_set1_epi8(OPEN);
    for(int i=0;i<n;i++){
        __m128i r=_mm_loadu_si128((const __m128i*)(target+i));
        __m128i eq=_mm_cmpeq_epi8(r,_mm_set1_epi8(read[i]));
        ins=_mm_srli_si128(_mm_subs_epu8(_mm_max_epu8(_mm_subs_epu8(h,open),ins),one),1);
        h=_mm_max_epu8(ins,_mm_subs_epu8(h,_mm_andnot_si128(eq,_mm_set1_epi8(MM))));
        __m128i del=_mm_slli_si128(_mm_subs_epu8(h,_mm_set1_epi8(OPEN+1)),1);
        del=_mm_max_epu8(del,_mm_slli_si128(_mm_subs_epu8(del,one),1));
        del=_mm_max_epu8(del,_mm_slli_si128(_mm_subs_epu8(del,_mm_set1_epi8(2)),2));
        del=_mm_max_epu8(del,_mm_slli_si128(_mm_subs_epu8(del,_mm_set1_epi8(4)),4));
        del=_mm_max_epu8(del,_mm_slli_si128(_mm_subs_epu8(del,_mm_set1_epi8(8)),8));
        h=_mm_max_epu8(h,del);
        if(Trace) _mm_store_si128((__m128i*)matrix[i+1],h);
    }
    __m128i v=_mm_max_epu8(h,_mm_srli_si128(h,8));
    v=_mm_max_epu8(v,_mm_srli_si128(v,4));
    v=_mm_max_epu8(v,_mm_srli_si128(v,2));
    v=_mm_max_epu8(v,_mm_srli_si128(v,1));
    int val=_mm_cvtsi128_si32(v)&255;
    if(Trace && val>0){
        int d=__builtin_ctz(_mm_movemask_epi8(_mm_cmpeq_epi8(h,_mm_set1_epi8(val))));
        int end=pos+n+d-BAND;
        int i=n, run=0, nr=0;
        struct Step {int len;char code;} steps[100];
        while(i>0){
            int t=matrix[i][d];
            if(matrix[i-1][d]-MM*(read[i-1]!=target[i-1+d])==t){
                --i; ++run; continue;
            }
            if(run) steps[nr++]={run,'M'};
            run=0;
            int l=1;
            for(;l<=15;l++){
                if(d+l<16 && i>=l && matrix[i-l][d+l]-OPEN-l==t){
                    d+=l; i-=l; steps[nr++]={l,'I'}; break;
                }
                if(d>=l && matrix[i][d-l]-OPEN-l==t){
                    d-=l; steps[nr++]={l,'D'}; break;
                }
            }
            if(l>15) return 255;
        }
        if(run) steps[nr++]={run,'M'};
        out->pos=pos+d-BAND;
        out->span=end-out->pos;
        out->cigar.clear();
        while(nr){--nr; op(out->cigar,steps[nr].len,steps[nr].code);}
    }
    return 255-val;
}
struct Cand {
    u32 key;
    int support;
    int cost=300;
    int ungap=300;
    int p() const {return key&~REV;}
    bool rc() const {return key&REV;}
};
struct ShortRead {
    int n;
    const char* f;
    char r[MAXSHORT+32];
    vector<Seed> seeds;
    vector<Cand> cand;
    const char* seq(bool rc) const {return rc?r:f;}
    void init(const Read& a){
        n=a.seq.size();
        if(n>MAXSHORT) fail("unexpected short read length");
        f=a.seq.data();
        revcomp(f,r,n);
        indexer.query(a.seq,seeds);
        cand.clear();
    }
    // The cheapest minimizer internal to a matched 31-mer is a complete
    // witness list for that word. Demand w-1 bases on either side of the
    // seed so that its selection cannot depend on flanking sequence.
    bool uniqueWord(int q) const {
        const int k=indexer.k,w=indexer.w;
        const Seed* z=nullptr;
        for(auto& s:seeds) {
            int t=int(s.pos&~REV)-q;
            if(t<w-1) continue;
            if(t>31-k-(w-1)) break;
            if(s.n && (!z || z->n>s.n)) z=&s;
        }
        if(!z){
            indexer.scan(f+q,k+w-1,[&](Word word){
                for(auto& s:seeds)
                    if((s.pos&~REV)==(word.pos&~REV)+q && s.n) z=&s;
            });
        }
        if(!z || z->n>4096) return false;
        if(z->n==1) return true;
        int offset=(z->pos&~REV)-q;
        bool found=false;
        for(int i=0;i<z->n;i++){
            u32 hit=z->list[i].pos;
            bool rc=(hit^z->pos)&REV;
            int pos=(hit&~REV)-(rc?31-k-offset:offset);
            if(!memcmp(refg.at(pos),rc?r+n-31-q:f+q,31)){
                if(found) return false;
                found=true;
            }
        }
        return found;
    }
    bool uniqueRun(const Cand& c) const {
        auto q=seq(c.rc());
        auto match=[&](int pos){
            const char* g=refg.at(pos);
            int l=0;
            for(int i=0;i<=n;i++) {
                if(i<n && q[i]==g[i]) continue;
                if(i-l>=31) {
                    int a=c.rc()?n-i:l, b=a+i-l-31;
                    if(uniqueWord(a)) return true;
                    if(a<b && uniqueWord(b)) return true;
                    for(int j=a+1;j<b;j++) if(uniqueWord(j)) return true;
                }
                l=i+1;
            }
            return false;
        };
        if(match(c.p())) return true;
        if(c.cost<c.ungap){
            unsigned seen=1u<<12;
            for(auto& s:seeds) if(s.n<=64) for(int j=0;j<s.n;j++){
                u32 key=diagonal(s.list[j].pos,s.pos,n,indexer.k);
                unsigned bit=key-c.key+12;
                if(bit<=24 && !(seen>>bit&1)){
                    seen|=1u<<bit;
                    if(match(key&~REV)) return true;
                }
            }
        }
        return false;
    }
    void score(Cand& c){
        if(c.cost!=300) return;
        const char* s=seq(c.rc());
        c.ungap=hamming(s,refg.at(c.p()),n)*MM;
        c.cost=c.ungap;
        if(c.cost>=max(5,n/14)*MM) c.cost=min(c.cost,banded<false>(s,n,c.p()));
    }
    Alignment trace(Cand c,int mq){
        Alignment a{c.p(),n,mq,c.rc(),{}};
        if(c.cost<c.ungap) banded<true>(seq(c.rc()),n,c.p(),&a);
        auto& chr=refg.ctg[refg.id(a.pos)];
        if(a.pos<chr.start || a.pos+a.span>chr.end){
            int id=refg.id(c.p()+n/2);
            auto& ct=refg.ctg[id];
            if(ct.end-ct.start<n) return {};
            a={clamp(c.p(),ct.start,ct.end-n),n,min(mq,15),c.rc(),{}};
        }
        return a;
    }
};
