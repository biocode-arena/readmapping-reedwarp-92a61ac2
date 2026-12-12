#pragma once
#include <algorithm>
#include <array>
#include <charconv>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <cstdlib>
#include <fstream>
#include <string>
#include <string_view>
#include <vector>
#include <thread>
#include <mutex>
#include <condition_variable>
#include <numeric>
#include <immintrin.h>
#include <omp.h>
using namespace std;
using u32 = uint32_t;
using u64 = uint64_t;
constexpr u32 REV = 1u << 31;
constexpr int PAD = 1024;

[[noreturn]] void fail(const string& msg) {
    fprintf(stderr,"Reedwarp: %s\n",msg.c_str());
    exit(1);
}
const auto epoch = chrono::steady_clock::now();
double elapsed() {
    return chrono::duration<double>(chrono::steady_clock::now()-epoch).count();
}

struct Contig {string name; int start,end;};
struct Genome {
    string bases;
    vector<Contig> ctg;
    vector<int> lookup;
    void load(const string& path) {
        ifstream in(path); string s;
        bases.reserve(1<<25);
        while(getline(in,s)){
            if(s.empty()) continue;
            if(s[0]=='>') {
                bases.append(PAD,'N');
                ctg.push_back({s.substr(1,s.find_first_of(" \r\t")-1),int(bases.size()),int(bases.size())});
            } else {
                if(s.back()=='\r') s.pop_back();
                if(ctg.empty()) fail("invalid FASTA");
                bases+=s;
                ctg.back().end=bases.size();
            }
        }
        if(ctg.empty()) fail("cannot load reference");
        bases.append(PAD,'N');
        if(bases.size()>=REV) fail("reference too large");
        for(int i=0;i<(int)bases.size();i+=1024) {
            int c=lookup.empty()?0:lookup.back();
            while(c+1<(int)ctg.size() && ctg[c+1].start<=i) ++c;
            lookup.push_back(c);
        }
    }
    int id(int p) const {
        int c=lookup[p>>10];
        return c+(c+1<(int)ctg.size() && ctg[c+1].start<=p);
    }
    const char* at(int p) const {return bases.data()+p;}
} refg;

inline char comp(char c) {
    return c=='N'?'N':(c ^ (c & 2 ? 4 : 21));
}
void revcomp(const char* src,char* dst,int n) {
    for(int i=0;i<n;i++) dst[i]=comp(src[n-1-i]);
}
struct Read {string_view name,seq,qual;};
struct Alignment {
    int pos=0,span=0,mq=0;
    bool rc=false;
    string cigar;
};
inline void appendInt(string& s,int n) {
    char b[16];
    s.append(b,to_chars(b,b+16,n).ptr);
}
inline void op(string& s,int len,char code) {
    if(len>0){appendInt(s,len);s+=code;}
}
void record(string& out,string_view name,const Alignment& a,int flag=0,const Alignment* b=nullptr) {
    int c=a.pos?refg.id(a.pos):-1;
    int d=b && b->pos?refg.id(b->pos):-1;
    if(!a.pos) flag|=4;
    if(a.rc) flag|=16;
    if(b) flag|=(!b->pos?8:0)|(b->rc?32:0)|1;
    out+=name; out+='\t'; appendInt(out,flag); out+='\t';
    if(c>=0) {
        out+=refg.ctg[c].name; out+='\t';
        appendInt(out,a.pos-refg.ctg[c].start+1);
        out+='\t'; appendInt(out,a.mq); out+='\t';
        if(a.cigar.empty()) op(out,a.span,'M'); else out+=a.cigar;
    } else out+="*\t0\t0\t*";
    if(d>=0) {
        out+='\t';
        if(c==d) out+='='; else out+=refg.ctg[d].name;
        out+='\t'; appendInt(out,b->pos-refg.ctg[d].start+1);
        out+='\t';
        int len=0;
        if(c==d){
            len=max(b->pos+b->span,a.pos+a.span)-min(a.pos,b->pos);
            if(a.pos>b->pos || (a.pos==b->pos && (flag&128))) len=-len;
        }
        appendInt(out,len);
    } else out+="\t*\t0\t0";
    out+="\t*\t*\n";
}
