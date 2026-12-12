#pragma once
#include "index.h"
#include "wave.h"

struct Anchor {
    int q,r,bonus;
    int diag() const {return r-q;}
};
struct Chain {
    int score=0;
    bool rc=false;
    int cid=-1;
    vector<Anchor> path;
    int offset() const {return path[path.size()/2].diag();}
    int length() const {return path.empty()?0:path.back().q-path.front().q+indexer.k;}
};

struct LongMapper {
    struct Hit {u32 key;int q,bonus;};
    vector<Seed> seeds;
    vector<Hit> hits;
    vector<Anchor> anchors;
    vector<Chain> rivals;
    vector<int> pred,dp;
    string rev,qr,rr;
    Cigar cigar;
    Bridge bridge;
    bool hifi;
    int n,k,width;

    // Best increasing path through the anchors of one diagonal neighborhood.
    // Score only new bases of overlapping words. For an indel, discount
    // large changes in diagonal more gently across a long unseeded gap.
    Chain chain(bool rc) {
        Chain result;
        if(anchors.empty()) return result;
        result.rc=rc;
        sort(anchors.begin(),anchors.end(),[](Anchor a,Anchor b){return a.q!=b.q?a.q<b.q:a.r<b.r;});
        dp.resize(anchors.size()); pred.resize(anchors.size());
        int best=0;
        for(int i=0;i<(int)anchors.size();i++){
            auto a=anchors[i];
            int s=k*4+a.bonus,bp=-1;
            auto consider=[&](int j){
                auto b=anchors[j];
                int l=a.q-b.q,h=a.r-b.r;
                if(min(l,h)<1) return;
                int gap=abs(l-h);
                if(gap && (min(l,h)<k || gap>90+l/6)) return;
                int add=min(k,l)*4;
                if(gap) add-=4+min(48,gap*2);
                int score=dp[j]+add+a.bonus;
                if(score>s) s=score,bp=j;
            };
            if(i) {
                consider(best);
                if(bp!=best || a.diag()!=anchors[best].diag()){
                    for(int j=i-1;j>=max(0,i-20);--j)
                        if(j!=best && dp[j]+4*k+a.bonus>s) consider(j);
                }
            }
            dp[i]=s; pred[i]=bp;
            if(s>dp[best]) best=i;
        }
        result.score=dp[best];
        result.cid=refg.id(anchors[best].r);
        for(int i=best;i>=0;i=pred[i]) result.path.push_back(anchors[i]);
        reverse(result.path.begin(),result.path.end());
        return result;
    }

    int bonus(int n) const {return n==1?24:n<=3?12:n<=8?6:0;}
    void findChains(int limit,Chain& winner,int& runner) {
        rivals.clear();
        hits.clear();
        size_t budget=50000+size_t(n)*10;
        int total=0;
        for(auto& s:seeds) if(s.n<=limit) total+=s.n;
        int stride=max(1,int((total+budget-1)/budget));
        int row=0;
        for(auto& s:seeds) if(s.n && s.n<=limit){
            if(s.n>8 && row++%stride) continue;
            for(int j=0;j<s.n;++j){
                u32 key=diagonal(s.list[j].pos+n,s.pos,n,k);
                int qp=s.pos&~REV;
                hits.push_back({key,(key&REV)?n-k-qp:qp,bonus(s.n)});
            }
        }
        if(hits.empty()) return;
        sort(hits.begin(),hits.end(),[](Hit a,Hit b){return a.key<b.key;});
        // Keep the strongest sliding interval for each coarse bucket.
        struct Peak {int weight; u32 key; int lo,hi;};
        vector<Peak> peaks;
        int weight=0;
        for(int l=0,i=0;i<(int)hits.size();i++){
            auto t=hits[i]; weight+=10+t.bonus;
            while(t.key-hits[l].key>u32(width)){
                weight-=10+hits[l].bonus; ++l;
            }
            u32 key=hits[(l+i)/2].key;
            if(peaks.empty() || key-peaks.back().key>u32(width/2))
                peaks.push_back({weight,key,l,i+1});
            else if(weight>peaks.back().weight) peaks.back()={weight,key,l,i+1};
        }
        int count=min(24,int(peaks.size()));
        partial_sort(peaks.begin(),peaks.begin()+count,peaks.end(),[](auto a,auto b){return a.weight>b.weight;});
        winner=Chain{}; runner=0;
        for(int z=0;z<count;z++) {
            Peak p=peaks[z];
            if(z>=2 && p.weight*8<peaks[0].weight) break;
            bool rc=p.key&REV;
            int cid=refg.id(int(p.key&~REV)-n+hits[(p.lo+p.hi-1)/2].q);
            auto& contig=refg.ctg[cid];
            anchors.clear();
            for(int i=p.lo;i<p.hi;i++){
                auto t=hits[i]; int r=int(t.key&~REV)-n+t.q;
                if(r>=contig.start && r+k<=contig.end) anchors.push_back({t.q,r,t.bonus});
            }
            auto cur=chain(rc);
            if(!cur.score) continue;
            bool diff=winner.score && (winner.rc!=rc || winner.cid!=cid || abs(cur.offset()-winner.offset())>max(width,n/4));
            if(cur.score>winner.score) {
                if(diff) {
                    runner=winner.score;
                    rivals.push_back(move(winner));
                }
                winner=move(cur);
            } else if(diff) {
                runner=max(runner,cur.score);
                rivals.push_back(move(cur));
            }
        }
    }

    // Recover frequent matches in the narrow corridor of the winning locus.
    void fill(Chain& c,int limit) {
        anchors=c.path;
        size_t i=0;
        auto& g=refg.ctg[c.cid];
        for(int j=0;j<(int)seeds.size();++j) {
            auto& s=seeds[c.rc?seeds.size()-1-j:j];
            if(s.n<=limit) continue;
            int q=s.pos&~REV;
            if(c.rc) q=n-k-q;
            while(i+1<c.path.size() && c.path[i+1].q<=q) ++i;
            int d=c.path[i].diag();
            int err=abs(c.path[i].q-q);
            if(i+1<c.path.size() && err>abs(q-c.path[i+1].q)){
                d=c.path[i+1].diag();err=abs(q-c.path[i+1].q);
            }
            int mid=q+d, tol=18+err/(hifi?40:12);
            int lo=max(g.start,mid-tol),hi=min(g.end-k,mid+tol);
            auto e=s.list+s.n;
            auto it=s.list;
            if(s.n>40) it=lower_bound(it,e,lo,[](const Entry& x,int a){return int(x.pos&~REV)<a;});
            int best=tol+1,pos=-1;
            for(;it!=e && int(it->pos&~REV)<=hi;++it){
                int r=it->pos&~REV;
                if(r>=lo && bool((it->pos^s.pos)&REV)==c.rc && abs(mid-r)<best)
                    best=abs(mid-r),pos=r;
            }
            if(pos>=0) anchors.push_back({q,pos,bonus(s.n)});
        }
        if(anchors.size()>c.path.size()) {
            Chain full=chain(c.rc);
            if(full.length()>=c.length()-50) c=move(full);
        }
    }

    Alignment extend(string_view seq,const Chain& c,int mq) {
        const char* q=seq.data();
        if(c.rc){rev.resize(n);revcomp(q,rev.data(),n);q=rev.data();}
        auto& g=refg.ctg[c.cid];
        cigar.runs.clear();
        auto a=c.path.front();
        int head=min(a.r-g.start,a.q+a.q/5+28);
        qr.assign(q,a.q); rr.assign(refg.at(a.r-head),head);
        reverse(qr.begin(),qr.end()); reverse(rr.begin(),rr.end());
        int start=a.r-bridge.solve(qr.data(),a.q,rr.data(),head,true,true,cigar);
        cigar.put(k,'M');
        int x=a.q+k,y=a.r+k;
        for(size_t i=1;i<c.path.size();i++){
            auto b=c.path[i];
            int overlap=max(0,x-b.q);
            if(!overlap) bridge.solve(q+x,b.q-x,refg.at(y),b.r-y,false,false,cigar);
            cigar.put(k-overlap,'M');
            x=b.q+k;y=b.r+k;
        }
        int end=y+bridge.solve(q+x,n-x,refg.at(y),min(g.end-y,n-x+(n-x)/5+28),true,false,cigar);
        return {start,end-start,mq,c.rc,cigar.format()};
    }
    // Used only for close competing chains, immediately after extend().
    int editCost(const Alignment& a,string_view seq) const {
        const char* q=a.rc?rev.data():seq.data();
        const char* g=refg.at(a.pos);
        int score=0;
        for(auto u:cigar.runs){
            if(u.code=='M'){
                for(int i=0;i<u.len;i++) score+=q[i]!=g[i];
            } else if(u.code=='S') score+=4+u.len/3;
            else score+=u.len;
            if(u.code!='D') q+=u.len;
            if(u.code=='D' || u.code=='M') g+=u.len;
        }
        return score;
    }
    void map(const Read& r,bool isHifi,string& out) {
        hifi=isHifi;
        n=r.seq.size(); k=indexer.k;
        width=60+n/(hifi?45:18);
        indexer.query(r.seq,seeds);
        int limit=4,runner=0;
        Chain c;
        findChains(limit,c,runner);
        if(c.length()<n*3/5 || (int)c.path.size()<max(6,n/350) || runner*5>c.score*4){
            limit=64;
            findChains(limit,c,runner);
            if(c.length()<n/2 || c.path.size()<4){
                limit=1024;
                findChains(limit,c,runner);
            }
        }
        if(c.path.empty()){
            limit=8192;
            findChains(limit,c,runner);
        }
        if(c.path.empty()){record(out,r.name,{});return;}
        int mq=clamp((c.score-runner)*60/(120+c.score/6),0,60);
        if(c.path.size()<6 || c.length()<n/2) mq=min(mq,6);
        int initial=c.score;
        fill(c,limit);
        auto aln=extend(r.seq,c,mq);
        if(!rivals.empty() && runner*4>=initial*3){
            int top=editCost(aln,r.seq),second=INT32_MAX;
            sort(rivals.begin(),rivals.end(),[](auto& a,auto& b){return a.score>b.score;});
            int cutoff=rivals[0].score*9/10;
            for(int j=0;j<min(8,int(rivals.size()));j++){
                auto& alt=rivals[j];
                if(alt.score<cutoff) break;
                if(alt.length()<c.length()*2/3) continue;
                fill(alt,limit);
                auto other=extend(r.seq,alt,0);
                int cost=editCost(other,r.seq);
                if(cost<top) {
                    second=top;top=cost;
                    aln=move(other);
                } else second=min(second,cost);
            }
            if(second!=INT32_MAX) aln.mq=min(60,(second-top)*(hifi?10:6));
        }
        record(out,r.name,aln);
    }
};
