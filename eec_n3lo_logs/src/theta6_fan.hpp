#pragma once
#include "theta6_family.hpp"
// Build the common fan of all bridge caps.  A cone is described by vanishing
// external coordinates and by its minimizers in each cap family.
namespace th6 {
struct Face {
    U64 z[4]{};
    void set(int j){assert(j<256);z[j/64]|=(U64(1)<<(j%64));}
    void clear(int j){z[j/64]&=~(U64(1)<<(j%64));}
    int count()const{int x=0;for(auto w:z)x+=__builtin_popcountll(w);return x;}
    bool includes(const Face& f)const{
        for(int j=0;j<4;j++)if(f.z[j]&~z[j])return false;
        return true;
    }
    Face operator&(const Face& y)const{
        Face a;for(int j=0;j<4;j++)a.z[j]=z[j]&y.z[j];return a;
    }
};
using Dir=array<int,NS>;
struct Ray {
    Dir v{};
    Face f;
};
using Fan=vector<Ray>;
inline void mix(Dir& t,const Dir& a,const Dir& b,int x,int y,int ncol){
    assert(x>0&&y>0);
    LL raw[NS],g=0;
    for(int k=0;k<ncol;k++){
        raw[k]=LL(x)*a[k]+LL(y)*b[k];
        g=gcd(g,raw[k]);
    }
    assert(g>0);
    for(int k=0;k<ncol;k++){
        assert(raw[k]>=0&&raw[k]/g<1000000);
        t[k]=int(raw[k]/g);
    }
}
struct Chart {
    int dim,rank,nbits=0;
    Fan rays;
    Face guards,starts;
    vector<int> begin;
    bool compatible(const Face& f)const{
        for(int j=0;j<4;j++)if((((f.z[j]|guards.z[j])-starts.z[j])&guards.z[j])!=guards.z[j])return false;
        return true;
    }
    void add(const Caps& cs,int offset){
        // Introduce one active cap slot at a time, eliminate it before the next.
        for(auto& r:rays)r.f.set(offset);
        Ray slack;
        slack.v[dim]=1;
        for(int j=0;j<offset;j++)if(!(guards.z[j/64]>>(j%64)&1))slack.f.set(j);
        rays.push_back(slack);
        for(int j=1;j<int(cs.size());j++){
            vector<int> side;
            vector<int> lt,gt;
            Fan out;
            Linear row=cs[j]-cs[0];
            for(int k=0;k<int(rays.size());k++){
                auto v=value(row,rays[k].v)+rays[k].v[dim];
                side.push_back(v);
                if(v<0)lt.push_back(k);
                else{
                    out.push_back(rays[k]);
                    if(v==0)out.back().f.set(offset+j);
                    else gt.push_back(k);
                }
            }
            for(int x:lt)for(int y:gt){
                Face f=rays[x].f&rays[y].f;
                if(!compatible(f)||f.count()<rank-1)continue;
                bool ok=true;
                for(int t=0;t<int(rays.size());t++)if(t!=x&&t!=y&&rays[t].f.includes(f)){
                    ok=false;break;
                }
                if(!ok)continue;
                Ray v;
                v.f=f;v.f.set(offset+j);
                mix(v.v,rays[x].v,rays[y].v,side[y],-side[x],dim+1);
                out.push_back(v);
            }
            rays.swap(out);
        }
        auto it=remove_if(rays.begin(),rays.end(),[&](Ray& r){
            if(r.v[dim]!=value(cs[0],r.v)-minimum(cs,r.v))return true;
            r.v[dim]=0;return false;
        });
        rays.erase(it,rays.end());
    }
    explicit Chart(const Family& e):dim(e.dim),rank(e.dim),nbits(e.dim){
        for(int i=0;i<dim;i++){
            Ray r;
            r.v[i]=1;
            for(int j=0;j<dim;j++)if(i!=j)r.f.set(j);
            rays.push_back(r);
        }
        for(auto& caps:e.families){
            int len=int(caps.size());
            if(nbits%64+len>=64)nbits=(nbits+63)/64*64;
            int start=nbits;
            begin.push_back(start);
            add(caps,start);
            starts.set(start);guards.set(start+len);
            nbits+=len+1;rank++;
        }
        set<Dir> test;
        for(auto& r:rays){
            assert(compatible(r.f));
            assert(test.insert(r.v).second);
            for(int j=0;j<int(e.families.size());j++){
                int lo=minimum(e.families[j],r.v);
                for(int i=0;i<int(e.families[j].size());i++){
                    int b=begin[j]+i;
                    assert((value(e.families[j][i],r.v)==lo)==bool(r.f.z[b/64]>>(b%64)&1));
                }
            }
        }
    }
};
} // namespace th6
