#pragma once
#include "common.h"

struct Cigar {
    struct Step {int len;char code;};
    vector<Step> runs;
    void put(int n,char op){
        if(n<=0) return;
        if(!runs.empty() && runs.back().code==op) runs.back().len+=n;
        else runs.push_back({n,op});
    }
    string format() const {
        string s;
        s.reserve(runs.size()*3);
        for(auto u:runs) op(s,u.len,u.code);
        return s;
    }
};

// Extend an exact chain across a gap. At each edit distance, retain the
// furthest reachable query coordinate on each (reference - query) diagonal.
// At an open end, allow unused reference sequence for free.
struct Bridge {
    struct Reach {int x; int move;};
    vector<Reach> wave;
    Cigar rev;
    int solve(const char* q,int m,const char* r,int n,bool open,bool backwards,Cigar& out) {
        if(m==0) {
            if(!open) out.put(n,'D');
            return open?0:n;
        }
        if(!n){
            out.put(m,open?'S':'I');
            return 0;
        }
        auto snake=[&](int x,int d){
            int end=min(m,n-d);
            while(x+8<=end) {
                u64 a,b;
                memcpy(&a,q+x,8); memcpy(&b,r+x+d,8);
                u64 diff=a^b;
                if(diff) return x+(__builtin_ctzll(diff)>>3);
                x+=8;
            }
            while(x<end && q[x]==r[x+d]) ++x;
            return x;
        };
        int x=snake(0,0);
        if(x==m && (open || n==m)){out.put(m,'M');return m;}
        int cap=min(420,16+m/5+(open?0:abs(n-m)));
        if((int)wave.size()<(cap+1)*(cap+1)) wave.resize((cap+1)*(cap+1));
        wave[0]={x,0};
        int endD=0,dist=0;
        for(int e=1;e<=cap && !dist;e++){
            auto prev=wave.data()+(e-1)*e;
            auto curr=wave.data()+e*(e+1);
            for(int d=-e;d<=e;d++){
                int a=-1,step=0;
                // A mismatch stays on this diagonal. An insertion moves left.
                if(d>-e && d<e && prev[d].x>=0 && prev[d].x<m && prev[d].x+d<n)
                    a=prev[d].x+1;
                if(d<e-1 && prev[d+1].x>=a && prev[d+1].x>=0 && prev[d+1].x<m)
                    a=prev[d+1].x+1,step=1;
                if(d>1-e && prev[d-1].x>a && prev[d-1].x+d<=n)
                    a=prev[d-1].x,step=-1;
                if(a>=0) a=snake(a,d);
                curr[d]={a,step};
                if(a==m && (open || a+d==n)){
                    if(!dist || abs(d)<abs(endD)) {dist=e; endD=d;}
                    if(!open) break;
                }
            }
        }
        if(!dist){
            // Bound work for unanchored, highly divergent sequence.
            if(open){
                out.put(m,'S'); return 0;
            }
            out.put(min(m,n),'M');
            out.put(m-n,'I');out.put(n-m,'D');
            return n;
        }
        int d=endD;
        rev.runs.clear();
        for(int e=dist;e>=1;--e){
            auto a=wave[e*(e+1)+d];
            d+=a.move;
            int run=a.x-wave[e*(e-1)+d].x-(a.move!=-1);
            rev.put(run,'M');
            rev.put(1,a.move>0?'I':a.move<0?'D':'M');
        }
        rev.put(wave[0].x,'M');
        if(backwards){
            for(auto t:rev.runs) out.put(t.len,t.code);
        } else {
            for(auto i=rev.runs.rbegin();i!=rev.runs.rend();++i) out.put(i->len,i->code);
        }
        return m+endD;
    }
};
