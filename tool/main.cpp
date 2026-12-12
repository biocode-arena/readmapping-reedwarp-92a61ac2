#include "short.h"
#include "long.h"
#include "input.h"

int main(int argc,char** argv){
    if(argc!=5) fail("expected ref.fa manifest.tsv output.sam threads");
    int threads=max(1,atoi(argv[4]));
    string path=argv[2],line;
    ifstream input(path);
    getline(input,line); if(!getline(input,line)) fail("missing manifest row");
    if(!line.empty() && line.back()=='\r') line.pop_back();
    size_t i=line.find('\t'),j=line.find('\t',i+1);
    if(i==string::npos || j==string::npos) fail("invalid manifest row");
    string tech=line.substr(i+1,j-i-1);
    bool paired=tech=="illumina";
    if(!paired && tech!="ont" && tech!="hifi") fail("unsupported technology");
    string dir=path.substr(0,path.find_last_of('/')+1);
    string files=line.substr(j+1);
    if(paired!=(files.find(',')!=string::npos)) fail("unexpected number of read files");
    Pipeline inputQueue(paired,threads);
    int num_io=inputQueue.start(dir,files);
    threads-=num_io;
    omp_set_num_threads(threads);
    refg.load(argv[1]);
    FILE* output=fopen(argv[3],"wb");
    if(!output) fail("cannot open output");
    for(auto& c:refg.ctg) fprintf(output,"@SQ\tSN:%s\tLN:%d\n",c.name.c_str(),c.end-c.start);
    if(!paired){indexer.k=16; indexer.w=11;}
    indexer.build(threads);
    fprintf(stderr,"Reedwarp: indexed %zu seeds in %.3fs\n",indexer.data.size(),elapsed());
    size_t total=0;
    vector<ShortMapper> shortMaps(threads);
    vector<LongMapper> longMaps(threads);
    vector<string> sam(threads);
    vector<Context*> maps;
    for(auto& sm:shortMaps) maps.push_back(&sm.context);
    for(int t=0;;t++){
        auto block=inputQueue.get(t);
        auto& r=block[0].reads;
        int n=r.size();
        if(!n) break;
        if(!t && paired) lib.estimate(r,block[1].reads);
        total+=n;
        #pragma omp parallel
        {
            int tid=omp_get_thread_num();
            auto& sm=shortMaps[tid];
            auto& lm=longMaps[tid];
            string& out=sam[tid];
            out.clear();
            #pragma omp for schedule(dynamic,8) nowait
            for(int i=0;i<n;i++) {
                if(paired) {
                    sm.context.ordinal=total-n+i;
                    sm.map(r[i],block[1].reads[i],out);
                }
                else lm.map(r[i],tech=="hifi",out);
            }
            if(fwrite(out.data(),1,out.size(),output)!=out.size()) fail("write error");
        }
        inputQueue.release(t);
        if(paired){
            // Keep repeat inference bounded on large or redundant genomes.
            size_t count=0;
            for(auto m:maps) count+=m->options.size();
            if(count>=3000000) {
                Context::resolve(maps,output,threads);
                for(auto m:maps) *m=Context{};
            }
        }
    }
    inputQueue.finish();
    if(paired) Context::resolve(maps,output,threads+num_io);
    if(fclose(output)!=0) fail("write error");
    fprintf(stderr,"Reedwarp: processed %zu %s in %.3fs\n",total,paired?"pairs":"reads",elapsed());
}
