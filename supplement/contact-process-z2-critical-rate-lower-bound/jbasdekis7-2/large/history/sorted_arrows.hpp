#pragma once
#include "geometry.hpp"
#include <queue>

// The parent generator emits oriented edges, without orbit or stabilizer factors.
// Each record is an exterior target and the signed source multiplier.
struct Record {
    code target;
    i64 value;
};
static_assert(sizeof(Record)==16);

#ifndef SORT_LIMIT
#define SORT_LIMIT (1u << 24)
#endif
static_assert(SORT_LIMIT>0);

// Sort and combine bounded runs. A zero sum is retained so that positions
// always refer to the full sequence of distinct exterior targets.
class SortedArrows {
    struct Run { FILE* file; size_t remaining; };
    vector<Run> runs;
    vector<Record> buffer;
    void compact(){
        sort(buffer.begin(),buffer.end(),[](Record a,Record b){return a.target<b.target;});
        size_t used=0;
        for(auto item:buffer){
            if(used && buffer[used-1].target==item.target) buffer[used-1].value+=item.value;
            else buffer[used++]=item;
        }
        buffer.resize(used);
    }
    void spill(){
        compact();
        FILE* f=tmpfile();
        assert(f && !buffer.empty());
        assert(fwrite(buffer.data(),sizeof(Record),buffer.size(),f)==buffer.size());
        assert(fflush(f)==0 && fseek(f,0,SEEK_SET)==0);
        runs.push_back({f,buffer.size()});
        buffer.clear();
    }
public:
    explicit SortedArrows(size_t bound){buffer.reserve(min(bound,size_t(SORT_LIMIT)));}
    void append(code key,i64 value){
        if(buffer.size()==SORT_LIMIT) spill();
        buffer.push_back({key,value});
    }
    template<class F> void replay(F visit){
        if(runs.empty()){
            compact();
            for(auto [key,z]:buffer) visit(key,z);
            return;
        }
        if(!buffer.empty()) spill();
        vector<Record>().swap(buffer);
        struct Head {
            Record item;
            size_t stream;
            bool operator<(const Head& other)const{return item.target>other.item.target;}
        };
        priority_queue<Head> heap;
        auto advance=[&](size_t i){
            Run& r=runs[i];
            if(!r.remaining) return;
            Record item;
            assert(fread(&item,sizeof(item),1,r.file)==1);
            heap.push({item,i});
            r.remaining--;
        };
        for(size_t i=0;i<runs.size();i++) advance(i);
        code previous=0;
        while(!heap.empty()){
            code key=heap.top().item.target;
            assert(key>previous);
            previous=key;
            i64 z=0;
            do {
                const Head h=heap.top();
                heap.pop();
                z+=h.item.value;
                advance(h.stream);
            } while(!heap.empty() && heap.top().item.target==key);
            visit(key,z);
        }
        for(auto r:runs){
            assert(r.remaining==0 && fgetc(r.file)==EOF && !ferror(r.file));
            assert(fclose(r.file)==0);
        }
    }
};
