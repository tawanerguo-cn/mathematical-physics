#pragma once
#include "theta6_blocks.hpp"
#include "theta6_fan.hpp"
namespace th6 {
struct Stats {
    LL cuts=0,checks=0,joins=0,high=0,outputs=0,kept=0,passes=0;
};
struct Solver {
    const Family& e;
    const Chart& base;
    const Block& b;
    int largest;
    int gap,delta,scale,dim,offset,required;
    Stats& stats;
    Solver(const Family& f,const Chart& c,const Block& g,int l,Stats& r):
            e(f),base(c),b(g),largest(l),stats(r){
        gap=e.dim;
        delta=gap+b.size;
        scale=delta+1;
        dim=scale+1;
        offset=192;
        assert(c.nbits<=offset);
        required=c.rank+b.size;
        assert(dim<=NS&&offset+b.size+2+int(b.terms.size())<=256);
    }
    bool allowed(const Face& f)const{
        if(!base.compatible(f))return false;
        int allzero=int(f.z[3]);
        bool nonzero=!(f.z[3]>>b.size&1);
        if(nonzero&&!(allzero&b.arm[largest]))return false;
        return int(bool(allzero&b.arm[0]))+int(bool(allzero&b.arm[1]))+int(bool(allzero&b.arm[2]))>=2;
    }
    int slack(const Term& t,const Dir& v)const{
        int value=-v[scale]+int(t.group!=largest)*v[delta];
        for(int mask=t.gap;mask;mask&=mask-1)value+=v[gap+low(mask)];
        return value+minimum(e.upper[t.mask],v);
    }
    void initialize(Fan& rays)const{
        Face axis_all{},external_all{};
        for(int i=0;i<b.size+2;i++)axis_all.set(offset+i);
        for(int i=0;i<e.dim;i++)external_all.set(i);
        for(int j=0;j<int(e.families.size());j++)for(int i=0;i<int(e.families[j].size());i++)
            external_all.set(base.begin[j]+i);
        for(auto& x:base.rays){
            if(minimum(e.upper[all],x.v))continue;
            rays.push_back(x);
            for(int j=0;j<4;j++)rays.back().f.z[j]|=axis_all.z[j];
        }
        for(int j=0;j<4;j++)external_all.z[j]|=axis_all.z[j];
        for(int i=0;i<b.size+2;i++){
            Ray x;
            x.v[gap+i]=1;
            x.f=external_all;
            x.f.clear(offset+i);
            if(allowed(x.f))rays.push_back(x);
        }
    }
    bool good(const Dir& v)const{
        if(!v[0]&&!v[1])return false;
        if(!value(e.W,v)||v[scale]<v[delta])return false;
        int s=v[scale]-v[delta];
        for(int i=0;i<b.size;i++)
            if(v[gap+i]>s+int(largest==b.path_of[i])*v[delta])return false;
        return true;
    }
    vector<Dir> run(){
        Fan rays,out;
        initialize(rays);
        auto walls=b.terms;
        stable_sort(walls.begin(),walls.end(),[&](auto& x,auto& y){
            auto value=[&](auto& q){return int(q.group!=largest)+ones(q.gap)-ones(q.mask);};
            return value(x)<value(y);
        });
        vector<int> plus,minus,vals;
        int used=offset+b.size+2;
        const unsigned coords=(1u<<(b.size+1))-1;
        const U64 flags=~((U64(1)<<(b.size+2))-1);
        const U64 external_mask=(1u<<e.dim)-1;
        int covered[64]{};
        vector<U64> local;
        vector<int> witness[64];
        for(auto& t:walls){
            stats.high=max(stats.high,LL(rays.size()));
            int n=int(rays.size());
            plus.clear();minus.clear();vals.resize(n);
            for(int k=0;k<n;k++){
                int x=vals[k]=slack(t,rays[k].v);
                if(x>0)plus.push_back(k);
                else if(x<0)minus.push_back(k);
            }
            if(minus.empty())continue;
            covered[used-offset]=t.gap|(int(t.group!=largest)<<b.size);
            local.resize(n);
            bool build=LL(minus.size())*plus.size()>2000;
            if(build)for(int a=b.size+2;a<used-offset;a++)witness[a].clear();
            for(int k=0;k<n;k++){
                local[k]=rays[k].f.z[3];
                if(build)for(U64 v=local[k]&flags;v;v&=v-1)witness[__builtin_ctzll(v)].push_back(k);
            }
            stats.cuts++;
            stats.checks+=LL(minus.size())*plus.size();
            out.clear();
            for(int k=0;k<n;k++)if(vals[k]>=0){
                out.push_back(rays[k]);
                if(!vals[k])out.back().f.set(used);
            }
            for(int i:minus)for(int j:plus){
                U64 both=local[i]&local[j];
                unsigned support=unsigned(~both)&coords;
                U64 active=both&flags;
                if(__builtin_popcountll(active)+1<__builtin_popcount(support))continue;
                Face f=rays[i].f&rays[j].f;
                int hasext=(f.z[0]&external_mask)!=external_mask;
                if(__builtin_popcountll(active)+1<__builtin_popcount(support)+hasext)continue;
                if(f.count()<required||!allowed(f))continue;
                int missing=int(support),best=-1;
                for(U64 v=active;v;v&=v-1){
                    int z=__builtin_ctzll(v);
                    missing&=~covered[z];
                    if(build&&(best<0||witness[z].size()<witness[best].size()))best=z;
                }
                // Pure x and delta rays are never cut. They block an edge unless
                // one of them is already the positive endpoint.
                if(missing&&(rays[j].v[scale]||__builtin_popcount(missing)>1||
                    !rays[j].v[gap+low(missing)]))continue;
                bool valid=true;
                stats.passes++;
                if(best>=0){
                    for(int k:witness[best])if((both&~local[k])==0&&k!=i&&k!=j&&rays[k].f.includes(f)){valid=false;break;}
                }else{
                    for(int k=0;k<n;k++)if((both&~local[k])==0&&k!=i&&k!=j&&rays[k].f.includes(f)){valid=false;break;}
                }
                if(!valid)continue;
                stats.joins++;
                Ray x;
                x.f=f;
                x.f.set(used);
                mix(x.v,rays[i].v,rays[j].v,vals[j],-vals[i],dim);
                assert(!slack(t,x.v));
                if(!minimum(e.upper[all],x.v))out.push_back(x);
            }
            rays.swap(out);used++;
        }
        vector<Dir> hits;
        stats.outputs+=rays.size();
        for(auto& r:rays)if(good(r.v)){
            hits.push_back(r.v);stats.kept++;
        }
        return hits;
    }
};
} // namespace th6
