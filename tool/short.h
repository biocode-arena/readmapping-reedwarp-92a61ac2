#pragma once
#include "index.h"
#include "align.h"
#include "context.h"

struct Library {
    int mean=350, sd=100;
    int maxD() const {return mean+5*sd+30;}
    int minD() const {return max(0,mean-5*sd-30);}
    int penalty(int d) const {
        double z=(d-mean)/double(sd);
        return int(0.5+0.8*z*z);
    }
    void estimate(const vector<Read>& r1,const vector<Read>& r2) {
        vector<int> spans;
        vector<Seed> seeds;
        auto locate=[&](const Read& r){
            indexer.query(r.seq,seeds);
            u32 key=0;
            int agree=0;
            for(auto& z:seeds) if(z.n==1) {
                u32 d=diagonal(z.list->pos,z.pos,r.seq.size(),indexer.k);
                if(!key || !agree) key=d;
                agree+=unsigned(d-key+12)<=24?1:-1;
            }
            return agree>1?key:0;
        };
        for(int i=0;i<min(4096,int(r1.size()));i++){
            u32 x=locate(r1[i]),y=locate(r2[i]);
            if(!x || !y || !((x^y)&REV)) continue;
            int d=int(x&~REV)-int(y&~REV);
            d=x&REV?int(r1[i].seq.size())+d:int(r2[i].seq.size())-d;
            if(d>0 && d<3000) spans.push_back(d);
        }
        size_t n=spans.size();
        if(n<64) return;
        sort(spans.begin(),spans.end());
        mean=spans[n/2];
        sd=clamp(int((spans[n*3/4]-spans[n/4])/1.349+0.5),15,500);
    }
} lib;

struct PairHit {
    int i,j,cost;
};
struct ShortMapper {
    Context context;
    ShortRead a,b;
    vector<u32> hits;
    vector<const Seed*> frequent;
    vector<PairHit> pairs;
    // Cluster close diagonals and represent each by its most frequent offset.
    void seed(ShortRead& x,bool expand=false) {
        hits.clear();
        frequent.clear();
        auto collect=[&](const Seed& s){
            for(int i=0;i<s.n;i++)
                hits.push_back(diagonal(s.list[i].pos,s.pos,x.n,indexer.k));
        };
        for(auto& s:x.seeds) if(s.n){
            if(s.n<=32) collect(s);
            else if(expand && s.n<=8192) frequent.push_back(&s);
        }
        if(expand && !frequent.empty()){
            // Prefer complete lists of the least abundant words over
            // taking only the first few copies of every word.
            sort(frequent.begin(),frequent.end(),[](auto a,auto b){return a->n<b->n;});
            for(auto s:frequent){
                collect(*s);
                if(hits.size()>=2400) break;
            }
        }
        auto& v=x.cand;
        v.clear();
        if(hits.empty()) return;
        sort(hits.begin(),hits.end());
        int n=hits.size();
        for(int i=0,j;i<n;i=j){
            int count=1,mode=1;
            u32 p=hits[i];
            j=i+1;
            while(j<n && hits[j]-hits[i]<=13){
                if(hits[j]==hits[j-1]) ++count; else count=1;
                if(count>mode){mode=count;p=hits[j];}
                ++j;
            }
            v.push_back({p,j-i});
        }
    }
    int distance(const Cand& x,const Cand& y) const {
        if(x.rc()==y.rc()) return -10000;
        return x.rc()?x.p()-y.p()+a.n:y.p()-x.p()+b.n;
    }
    void enumerate(){
        pairs.clear();
        int j=0;
        for(int i=0;i<(int)a.cand.size();i++){
            auto& x=a.cand[i];
            if(i && a.cand[i-1].rc()!=x.rc()) j=0;
            int dir=x.rc()?-1:1;
            int n=x.rc()?a.n:b.n;
            int center=x.p()-dir*n;
            u32 strand=x.rc()?0:REV;
            u32 lo=strand+max(0,center+(dir>0?lib.minD():-lib.maxD()));
            u32 hi=strand+max(0,center+(dir>0?lib.maxD():-lib.minD()));
            while(j<(int)b.cand.size() && b.cand[j].key<lo) ++j;
            for(int k=j;k<(int)b.cand.size() && b.cand[k].key<=hi;k++){
                auto& y=b.cand[k];
                pairs.push_back({i,k,-x.support-y.support});
                if(pairs.size()>20000) return;
            }
        }
    }
    // When no usable full seed was found in one mate, search a fragment
    // length window on the opposite strand for matching short words.
    void rescue(ShortRead& x,const ShortRead& other,int which){
        array<int16_t,4096> dict{};
        auto& c=other.cand[which];
        bool rc=!c.rc();
        int len=c.rc()?other.n:x.n;
        int mid=c.p()+(rc?1:-1)*(lib.mean-len),radius=lib.sd*5+20;
        int l=max(PAD/2,mid-radius),r=min((int)refg.bases.size()-PAD/2,mid+radius+x.n);
        if(r<=l) return;
        u32 code=0;
        auto q=x.seq(rc);
        for(int i=0;i<x.n;i++) {
            code=((code<<2)|((q[i]>>1)&3))&65535;
            if(i>=7) dict[(code*0x9e3779b1u)>>20]=i+1;
        }
        hits.clear();
        for(int i=l;i<r;i++){
            code=((code<<2)|((refg.bases[i]>>1)&3))&65535;
            int h=dict[(code*0x9e3779b1u)>>20]-1;
            if(h>=0 && i>=l+7 && !memcmp(q+h-7,refg.at(i-7),8))
                hits.push_back(i-h);
        }
        sort(hits.begin(),hits.end());
        vector<Cand> extra;
        for(int i=0,j;i<(int)hits.size();i=j) {
            for(j=i+1;j<(int)hits.size() && hits[j]-hits[i]<=9;++j);
            extra.push_back({hits[(i+j)/2]|(rc?REV:0u),j-i});
        }
        int take=min(5,(int)extra.size());
        partial_sort(extra.begin(),extra.begin()+take,extra.end(),[](auto c,auto d){return c.support>d.support;});
        for(int i=0;i<take;i++) {
            bool found=false;
            for(auto c:x.cand) if(abs(int(c.key-extra[i].key))<=8){found=true;break;}
            if(!found) x.cand.push_back(extra[i]);
        }
    }
    int bestSingle(ShortRead& x) {
        int best=-1,cut=1;
        if(x.cand.size()>32){
            int high=0;
            for(auto& c:x.cand) high=max(high,c.support);
            cut=max(1,high/3);
        }
        int cnt=0;
        for(int i=0;i<(int)x.cand.size();i++) {
            auto& c=x.cand[i];
            if(c.support<cut) continue;
            x.score(c);
            if(best<0 || c.cost<x.cand[best].cost) best=i;
            if(++cnt>=64) break;
        }
        return best;
    }
    void map(const Read& r1,const Read& r2,string& out) {
        a.init(r1); b.init(r2);
        seed(a);seed(b);
        enumerate();
        // If common words dominate a mate, one rare spurious match in a
        // different copy should not keep the true pair out of contention.
        auto weak=[](const ShortRead& r){
            int rare=0,common=0;
            for(auto& z:r.seeds) if(z.n) {
                if(z.n<=32) ++rare; else ++common;
            }
            return common>=3 && rare<=3;
        };
        bool expanded=pairs.empty() ||
            ((a.cand.size()>1 || b.cand.size()>1) && (weak(a)||weak(b)));
        if(expanded){
            seed(a,true);seed(b,true);
            enumerate();
        }
        if(pairs.empty()){
            int i=bestSingle(a),j=bestSingle(b);
            if(i>=0) rescue(b,a,i);
            if(j>=0) rescue(a,b,j);
            auto cmp=[](const Cand& c,const Cand& d){return c.key<d.key;};
            sort(a.cand.begin(),a.cand.end(),cmp);
            sort(b.cand.begin(),b.cand.end(),cmp);
            enumerate();
        }
        bool truncated=pairs.size()>96;
        if(truncated){
            auto cmp=[](PairHit x,PairHit y){return x.cost<y.cost;};
            nth_element(pairs.begin(),pairs.begin()+96,pairs.end(),cmp);
            pairs.resize(96);
        }
        int best=1000,second=1000,pi=-1,pj=-1;
        for(auto& p:pairs){
            auto& x=a.cand[p.i]; auto& y=b.cand[p.j];
            a.score(x); b.score(y);
            int d=distance(x,y);
            p.cost=x.cost+y.cost+lib.penalty(d);
            if(p.cost<best){second=best;best=p.cost;pi=p.i;pj=p.j;}
            else if(p.cost<second) second=p.cost;
        }
        Alignment aa,bb; bool proper=false;
        if(pi>=0 && best<(a.n+b.n)*MM/4){
            auto& x=a.cand[pi]; auto& y=b.cand[pj];
            int delta=second-best;
            if(delta<=12 && !truncated) {
                int alternatives=0;
                for(auto& p:pairs) alternatives+=p.cost<=best+12;
                if(alternatives<=40){
                    auto id=context.add(alternatives);
                    for(auto& p:pairs) if(p.cost<=best+12)
                        context.options.push_back({a.cand[p.i].key,b.cand[p.j].key,p.cost-best,0});
                    context.tag(a,x,id,0); context.tag(b,y,id,1);
                    context.todo.push_back({id,string(r1.name),string(r1.seq),string(r2.seq)});
                    return;
                }
            } else if(!truncated) {
                auto repeat=[](const ShortRead& r,int chosen){
                    int minCount=max(2,r.cand[chosen].support/3);
                    for(int i=0;i<(int)r.cand.size();i++)
                        if(i!=chosen && r.cand[i].support>=minCount) return true;
                    return false;
                };
                bool ta=repeat(a,pi),tb=repeat(b,pj);
                if(ta || tb) context.fix(a,x,ta,b,y,tb);
            }
            int mq=clamp(delta*3,0,60);
            if(delta==0) {
                int ties=0;
                for(auto& p:pairs) ties+=p.cost==best;
                if(ties==2) mq=1;
            } else if(delta>=5){
                if(a.uniqueRun(x) || b.uniqueRun(y)) mq=max(mq,20);
                else mq=min(mq,19);
            }
            if(min(x.support,y.support)<2 && x.support+y.support<6) mq=min(mq,12);
            if(x.cost>MM*a.n/7 || y.cost>MM*b.n/7) mq=min(mq,15);
            if(truncated) mq=mq>=20?20:min(mq,10);
            aa=a.trace(a.cand[pi],mq);
            bb=b.trace(b.cand[pj],mq);
            proper=aa.pos && bb.pos && refg.id(aa.pos)==refg.id(bb.pos);
        } else {
            pi=bestSingle(a);pj=bestSingle(b);
            if(pi>=0 && a.cand[pi].cost<a.n*MM/5) aa=a.trace(a.cand[pi],2);
            if(pj>=0 && b.cand[pj].cost<b.n*MM/5) bb=b.trace(b.cand[pj],2);
        }
        record(out,r1.name,aa,64+2*proper,&bb);
        record(out,r1.name,bb,128+2*proper,&aa);
    }
};
