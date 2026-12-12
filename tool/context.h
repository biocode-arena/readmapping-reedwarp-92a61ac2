#pragma once
#include "index.h"
#include "align.h"

// An edge connects two compatible placements of overlapping donor reads.
// The word need not occur in the reference. Non-reference words are
// particularly informative about which copy of a repeat was sampled.
struct Context {
    static constexpr int K=31, W=9, B=1024;
    struct Option {
        u32 x,y;
        int cost;
        float vote;
    };
    struct Node {u32 first, count;};
    // where packs word orientation, mate, mismatch indicator and both
    // query offsets. project() converts it to a stranded genome coordinate.
    struct WordTag {u32 hash,id,where;};
    struct Pending {
        u32 id;
        string name,seq1,seq2;
    };
    struct ReadView {u32 offset;u32 node;uint16_t len,mate;};
    vector<char> seqs;
    vector<ReadView> saved;
    vector<Node> nodes;
    vector<u32> order;
    u32 ordinal=0;
    vector<Option> options;
    vector<Pending> todo;
    array<vector<WordTag>,B> words;

    void tag(const ShortRead& a,Cand c,u32 id,int mate) {
        if(nodes[id].count<=5){
            saved.push_back({u32(seqs.size()),id,uint16_t(a.n),uint16_t(mate)});
            seqs.insert(seqs.end(),a.f,a.f+a.n);
            seqs.insert(seqs.end(),a.r,a.r+a.n);
        }
        u64 f=0,r=0;
        u32 ring[16],low=0;
        int last=-1,sent=-1;
        for(int i=0;i<a.n;++i){
            u64 code=(a.f[i]>>1)&3;
            f=((f<<2)|code)&((1ull<<(K*2))-1);
            r=(r>>2)|((code^2)<<(K*2-2));
            if(i<K-1) continue;
            u64 value=min(f,r);
            u32 h=mix(u32(value)^u32(value>>25)*0x91eb71a5u);
            ring[i&15]=(h&~1u)|(r<f);
            if(last<0 || h<low) low=h,last=i;
            else if(i-last==W){
                last=i; low=h;
                for(int j=i-1;j>i-W;j--) if(ring[j&15]<low) low=ring[j&15],last=j;
            }
            if(i<K+W-2 || last==sent) continue;
            sent=last;
            int offset=last-K+1;
            int q=c.rc()?a.n-K-offset:offset;
            bool novel=memcmp(refg.at(c.p()+q),a.seq(c.rc())+q,K);
            if(novel && c.cost<c.ungap) {
                for(int d=-7;d<=8;d++) if(d && !memcmp(refg.at(c.p()+q+d),a.seq(c.rc())+q,K)){
                    novel=false; break;
                }
            }
            u32 hkey=ring[last&15]&~1u;
            u32 at=(ring[last&15]<<31)|(u32(mate)<<30)|(u32(novel)<<29)|((a.n-K-offset)<<12)|offset;
            words[(hkey>>1)&(B-1)].push_back({hkey,id,at});
        }
    }
    u32 add(int count) {
        u32 id=nodes.size();
        order.push_back(ordinal);
        nodes.push_back({u32(options.size()),u32(count)});
        return id;
    }
    void fix(const ShortRead& a,Cand x,bool useA,const ShortRead& b,Cand y,bool useB) {
        u32 id=add(1);
        options.push_back({x.key,y.key,0,0});
        if(useA) tag(a,x,id,0);
        if(useB) tag(b,y,id,1);
    }
    struct Link {u32 src,dst;float weight;};
    struct Message {u32 dst;float weight;};
    static u32 project(Option v,u32 at) {
        u32 key=(at&(1u<<30))?v.y:v.x;
        return (key^(at&REV))+((at>>((key&REV)?12:0))&4095u);
    }
    // Substantial disagreement over the same reference interval is
    // evidence against assigning two fragments to the same copy.
    static void conflicts(vector<Context*>& maps,vector<Node>& nodes,vector<Option>& opts,
                          vector<u32>& nbase,vector<vector<Link>>& links,int threads){
        struct Tile {u32 pos,p,owner; uint16_t len,nopts; const char* seq;};
        vector<Tile> tiles;
        for(size_t t=0;t<maps.size();t++){
            for(auto a:maps[t]->saved) {
                auto x=nodes[nbase[t]+a.node];
                for(u32 i=x.first;i<x.first+x.count;i++){
                    u32 key=a.mate?opts[i].y:opts[i].x;
                    tiles.push_back({key&~REV,i,x.first,a.len,uint16_t(x.count),maps[t]->seqs.data()+a.offset+(key&REV?a.len:0)});
                }
            }
        }
        sort(tiles.begin(),tiles.end(),[](auto a,auto b){
            return a.pos!=b.pos?a.pos<b.pos:a.p<b.p;
        });
        #pragma omp parallel for schedule(dynamic,128) num_threads(threads)
        for(int i=0;i<(int)tiles.size();i++){
            auto a=tiles[i];
            auto& edges=links[omp_get_thread_num()];
            if(edges.size()>120000000u/threads) continue;
            for(int j=i+1;j<(int)tiles.size() && j<=i+64;j++){
                auto b=tiles[j];
                int d=b.pos-a.pos;
                int len=min(int(a.len)-d,int(b.len));
                if(len<44) break;
                if(a.owner==b.owner || (a.nopts==1 && b.nopts==1)) continue;
                int cap=3+len/32;
                int errors=hamming(a.seq+d,b.seq,len);
                if(errors<cap) continue;
                for(int s=-7;s<=7 && errors>=cap;s++) if(s){
                    int k=d+s;
                    int l=min(a.len-max(0,k),b.len+min(0,k));
                    errors=min(errors,hamming(a.seq+max(0,k),b.seq-min(0,k),l));
                }
                if(errors<cap) continue;
                float weight=min(5.f,1.5f*(errors-cap+1));
                if(a.nopts>1) edges.push_back({a.p,b.p,-weight});
                if(b.nopts>1) edges.push_back({b.p,a.p,-weight});
            }
        }
        for(auto m:maps){vector<char>().swap(m->seqs);vector<ReadView>().swap(m->saved);}
    }
    static void resolve(vector<Context*>& maps,FILE* output,int threads) {
        u32 nn=0,na=0;
        vector<u32> nbase;
        for(auto t:maps){
            nbase.push_back(nn);
            nn+=t->nodes.size();na+=t->options.size();
        }
        if(nn==na) return;
        vector<Node> nodes(nn);
        vector<Option> opts; opts.reserve(na);
        // Give hypotheses a stable order, near other hypotheses in the
        // same locus. Thread scheduling must not decide floating-point ties.
        struct Order {u32 pos,ordinal,m,i;};
        vector<Order> order;
        order.reserve(nn);
        for(u32 m=0;m<maps.size();++m){
            auto& t=*maps[m];
            for(u32 i=0;i<t.nodes.size();++i)
                order.push_back({t.options[t.nodes[i].first].x&~REV,t.order[i],m,i});
        }
        sort(order.begin(),order.end(),[](Order a,Order b){
            return a.pos!=b.pos?a.pos<b.pos:a.ordinal<b.ordinal;
        });
        vector<u32> work;
        for(auto id:order){
            auto& t=*maps[id.m];
            auto n=t.nodes[id.i];
            nodes[nbase[id.m]+id.i]={u32(opts.size()),n.count};
            if(n.count>1) work.push_back(opts.size());
            auto src=t.options.begin()+n.first;
            opts.insert(opts.end(),src,src+n.count);
        }
        vector<Order>().swap(order);
        for(auto t:maps) vector<Option>().swap(t->options);
        vector<vector<Link>> links(threads);
        #pragma omp parallel for schedule(dynamic,2) num_threads(threads)
        for(int bucket=0;bucket<B;++bucket){
            vector<WordTag> tags;
            for(size_t i=0;i<maps.size();i++){
                auto& words=maps[i]->words[bucket];
                for(auto t:words) tags.push_back({t.hash,t.id+nbase[i],t.where});
                vector<WordTag>().swap(words);
            }
            sort(tags.begin(),tags.end(),[](auto a,auto b){return a.hash<b.hash;});
            auto& edges=links[omp_get_thread_num()];
            if(edges.size()>90000000u/threads) continue;
            int n=tags.size();
            for(int i=0,j;i<n;i=j){
                j=i+1;
                while(j<n && tags[j].hash==tags[i].hash) ++j;
                if(j-i<2 || j-i>12) continue;
                for(int l=i;l<j;l++){
                    auto a=tags[l];auto x=nodes[a.id];
                    if(x.count<2) continue;
                    for(int h=i;h<j;h++){
                        auto b=tags[h];
                        if(a.id==b.id) continue;
                        auto y=nodes[b.id];
                        bool novel=(a.where&b.where)&(1u<<29);
                        if(!novel && j-i>5) continue;
                        float weight=(novel?5.0f:0.04f)*min(1.f,4.f/(j-i));
                        for(u32 p=x.first;p<x.first+x.count;p++){
                            u32 z=project(opts[p],a.where);
                            for(u32 q=y.first;q<y.first+y.count;q++){
                                if(z-project(opts[q],b.where)+10<=20) edges.push_back({p,q,weight});
                            }
                        }
                    }
                }
            }
        }
        conflicts(maps,nodes,opts,nbase,links,threads);
        // Convert thread-local edge lists to outgoing adjacency ranges.
        // Multiple shared words between two placements become one message.
        vector<u32> off(na+1,0);
        for(auto& v:links) for(auto e:v) off[e.src+1]++;
        partial_sum(off.begin(),off.end(),off.begin());
        vector<Message> edges(off.back());
        auto write=off;
        for(auto& v:links){
            for(auto e:v) edges[write[e.src]++]={e.dst,e.weight};
            vector<Link>().swap(v);
        }
        vector<float> active(na,0),next(na,0);
        for(auto x:nodes){
            if(x.count==1) active[x.first]=next[x.first]=1;
        }
        vector<int> counts(na);
        for(auto x:nodes) counts[x.first]=x.count;
        #pragma omp parallel for schedule(dynamic,256) num_threads(threads)
        for(u32 p=0;p<na;p++) {
            auto l=edges.begin()+off[p],r=edges.begin()+off[p+1];
            sort(l,r,[](Message a,Message b){return a.dst!=b.dst?a.dst<b.dst:a.weight<b.weight;});
            auto v=l;
            for(auto e=l;e!=r;++e){
                if(v>l && v[-1].dst==e->dst) v[-1].weight=min(10.f,v[-1].weight+e->weight);
                else *v++=*e;
            }
            write[p]=v-edges.begin();
        }
        vector<float> prior(na,0);
        for(u32 x:work){
            float total=0;
            for(u32 i=x;i<x+counts[x];i++){
                prior[i]=expf(-opts[i].cost*0.60f);
                total+=prior[i];
            }
            for(u32 i=x;i<x+counts[x];i++) prior[i]/=total;
        }
        // Synchronous updates. Fixed neighbors keep unit support. Weight the
        // alignment prior most strongly when it clearly favors one copy.
        for(int pass=0;pass<48;pass++){
            #pragma omp parallel for schedule(dynamic,128) num_threads(threads)
            for(size_t i=0;i<work.size();i++){
                u32 x=work[i]; u32 end=x+counts[x];
                float total=0,prob=0,inhibit=0;
                for(u32 p=x;p<end;p++){
                    float value=0,negative=0;
                    for(u32 j=off[p];j<write[p];++j){
                        float msg=edges[j].weight*active[edges[j].dst];
                        value+=max(msg,0.f);
                        negative-=min(msg,0.f);
                    }
                    total+=value;
                    inhibit+=negative;
                    opts[p].vote=negative;
                    prob=max(prob,prior[p]);
                    next[p]=value;
                }
                float w=prob>0.7f?55.f:prob>0.52f?15.f:0.02f;
                if(counts[x]==2){
                    // With just two hypotheses evidence against either
                    // one is positive evidence for the remaining choice.
                    for(u32 p=x;p<end;p++) next[p]=(next[p]+inhibit-opts[p].vote+w*prior[p])/(total+w+inhibit);
                } else{
                    float norm=0;
                    for(u32 p=x;p<end;p++){
                        next[p]=(next[p]+w*prior[p])/(1+opts[p].vote*0.015f+opts[p].cost);
                        norm+=next[p];
                    }
                    for(u32 p=x;p<end;p++) next[p]/=norm;
                }
            }
            swap(active,next);
        }
        #pragma omp parallel for schedule(dynamic,1) num_threads(threads)
        for(size_t mi=0;mi<maps.size();mi++) {
            string out;
            ShortRead a,b;
            for(auto& v:maps[mi]->todo){
                auto x=nodes[nbase[mi]+v.id];
                float best=-1e5,second=best;
                u32 which=x.first;
                for(u32 p=x.first;p<x.first+x.count;p++){
                    float score=active[p];
                    if(score>best) second=best,best=score,which=p;
                    else if(score>second) second=score;
                }
                float gap=best-second;
                int mq=min(19,int(best*20));
                a.init({v.name,v.seq1,{}}); b.init({v.name,v.seq2,{}});
                Cand c{opts[which].x,0},d{opts[which].y,0};
                a.score(c);b.score(d);
                if(gap>=0.55 && (a.uniqueRun(c) || b.uniqueRun(d))) mq=22;
                auto aa=a.trace(c,mq),bb=b.trace(d,mq);
                bool proper=aa.pos && bb.pos && refg.id(aa.pos)==refg.id(bb.pos);
                record(out,v.name,aa,64+2*proper,&bb);
                record(out,v.name,bb,128+2*proper,&aa);
                if(out.size()>1<<20){
                    if(fwrite(out.data(),1,out.size(),output)!=out.size()) fail("write error");
                    out.clear();
                }
            }
            if(fwrite(out.data(),1,out.size(),output)!=out.size()) fail("write error");
        }
    }
};
