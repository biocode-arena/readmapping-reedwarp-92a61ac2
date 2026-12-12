#pragma once
#include "common.h"

// Small subset of zlib's public gzip stream ABI.
extern "C" {
    void* gzopen(const char*,const char*);
    int gzbuffer(void*,unsigned);
    int gzread(void*,void*,unsigned);
    int gzclose(void*);
}
struct Chunk {
    string data;
    vector<Read> reads;
};
struct Input {
    void* gz=nullptr;
    string carry;
    bool eof=false;
    void open(const string& path){
        gz=gzopen(path.c_str(),"rb");
        if(!gz) fail("failed to open "+path);
        gzbuffer(gz,1<<18);
    }
    ~Input(){if(gz) gzclose(gz);}
    void load(Chunk& block,int limit) {
        auto& data=block.data;
        auto& reads=block.reads;
        constexpr size_t unit=1<<18;
        data.reserve(limit>=1000 ? (limit*414+unit) : (6<<20));
        data.assign(carry);
        reads.clear();
        reads.reserve(limit);
        size_t start=0;
        bool parseCarry=!carry.empty();
        while((int)reads.size()<limit && (parseCarry || !eof)){
            size_t mark=data.size();
            if(!parseCarry && data.capacity()<mark+unit){
                data.reserve(mark+unit);
                // Re-scan this block when growing the underlying storage
                // would invalidate views of the records parsed so far.
                reads.clear(); start=0;
            }
            if(!parseCarry){
                data.resize(mark+unit);
                int bytes=gzread(gz,data.data()+mark,unit);
                if(bytes<0) fail("invalid gzip stream");
                data.resize(mark+bytes);
                eof=!bytes;
                if(eof && !data.empty() && data.back()!='\n') data.push_back('\n');
            }
            parseCarry=false;
            const char* base=data.data();
            const char* end=base+data.size();
            while(start<data.size() && (int)reads.size()<limit) {
                const char* p=base+start;
                auto next=[end](const char* a) {
                    return (const char*)memchr(a,'\n',end-a);
                };
                auto l=next(p); if(!l) break;
                auto s=next(l+1); if(!s) break;
                auto plus=next(s+1); if(!plus) break;
                auto qual=next(plus+1); if(!qual) break;
                auto ename=l-(l>p && l[-1]=='\r');
                if(ename-p>=3 && ename[-2]=='/') ename-=2;
                auto len=s-l-1-(s>l+1 && s[-1]=='\r');
                if(l<=p || len<=0 || qual-plus-1<len) fail("invalid FASTQ");
                reads.push_back({string_view(p+1,ename-p-1),string_view(l+1,len),string_view(plus+1,len)});
                start=qual-base+1;
            }
        }
        carry.assign(data.data()+start,data.size()-start);
        if(eof && !carry.empty()) fail("incomplete FASTQ");
    }
};

// Each producer owns one gzip stream. Once all streams have filled a
// slot, the reads in it can be distributed across the mapping threads.
struct Pipeline {
    static constexpr int depth=6;
    struct Slot {
        int ready=0, seq=0;
        Chunk data[2];
    } queue[depth];
    mutex mu;
    condition_variable cv;
    int streams,limit;
    thread worker[2];
    Input input[2];
    bool parallel;
    Pipeline(bool paired,int threads):streams(1+paired),limit(paired?8192:160),parallel(threads>1+paired) {
        for(int i=0;i<depth;i++) queue[i].seq=i;
    }
    int start(const string& dir,const string& files) {
        input[0].open(dir+files.substr(0,files.find(',')));
        if(streams==2) input[1].open(dir+files.substr(files.find(',')+1));
        if(!parallel) return 0;
        for(int i=0;i<streams;i++) worker[i]=thread([this,i]{
            for(int t=0;;t++){
                auto& s=queue[t%depth];
                unique_lock<mutex> guard(mu);
                cv.wait(guard,[&]{return s.seq==t;});
                guard.unlock();
                input[i].load(s.data[i],limit);
                bool done=s.data[i].reads.empty();
                guard.lock();
                ++s.ready;
                guard.unlock();
                cv.notify_all();
                if(done) return;
            }
        });
        return streams;
    }
    Chunk* get(int t){
        auto& s=queue[t%depth];
        if(parallel){
            unique_lock<mutex> guard(mu);
            cv.wait(guard,[&]{return s.ready==streams;});
        } else {
            for(int i=0;i<streams;i++) input[i].load(s.data[i],limit);
        }
        if(streams==2 && s.data[0].reads.size()!=s.data[1].reads.size()) fail("inconsistent mate files");
        return s.data;
    }
    void release(int t){
        auto& s=queue[t%depth];
        if(parallel) {
            {lock_guard<mutex> guard(mu); s.seq+=depth; s.ready=0;}
            cv.notify_all();
        }
    }
    void finish(){
        for(auto& t:worker) if(t.joinable()) t.join();
    }
};
