#pragma once
// The four-spectator upper bounds of section 48. Positions 2 and 3 have c=0.
// Marked legs have indices 0,1. All 33 charts use only nonnegative coordinates.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <tuple>
#include <unordered_map>
#include <vector>
#ifdef NDEBUG
#error "Assertions must remain enabled"
#endif
namespace th6 {
using namespace std;
using LL=long long;
using U64=uint64_t;
constexpr int ND=10, NS=24;
using Linear=array<int,ND>;
using Caps=vector<Linear>;
using Mat=vector<int>;
constexpr int all=63;
inline int ones(int mask){return __builtin_popcount(unsigned(mask));}
inline int low(int mask){assert(mask);return __builtin_ctz(unsigned(mask));}
inline int slot(int i,int j){if(i<j)swap(i,j);return i*(i-1)/2+j;}
inline Linear unit(int i){Linear a{};a.at(i)=1;return a;}
inline Linear operator+(Linear a,const Linear& b){for(int i=0;i<ND;i++)a[i]+=b[i];return a;}
inline Linear operator-(Linear a,const Linear& b){for(int i=0;i<ND;i++)a[i]-=b[i];return a;}
template<class V> int value(const Linear& a,const V& v){
    int t=0;for(int i=0;i<ND;i++)t+=a[i]*v[i];
    return t;
}
template<class V> int minimum(const Caps& cs,const V& v){
    assert(!cs.empty());
    int h=value(cs[0],v);
    for(int j=1;j<int(cs.size());j++)h=min(h,value(cs[j],v));
    return h;
}
struct Family {
    int dim=5;
    Linear A=unit(0),B=unit(1),W=unit(2),QF=unit(3)+unit(4);
    Linear t[6]{},tau[6]{},u[6]{},v[6]{},c[6]{};
    Caps upper[64]; // nondominated linear forms, indexed by leaf mask
    Caps exact[15];
    vector<Caps> families; // all distinct, nontrivial support functions
    Linear fresh(){assert(dim<ND);return unit(dim++);}
    void diagonal(int group){
        Linear h=fresh();
        for(int i=2;i<6;i++)if(group>>i&1)for(int j=2;j<i;j++)if(group>>j&1)
            exact[slot(i,j)][0]=exact[slot(i,j)][0]+h;
        for(int l=1;l<ones(group);l++)QF=QF+h;
    }
    // internal non-root clusters of an unordered binary tree on a given set
    static vector<Mat> trees(int mask){
        if(ones(mask)==1)return {{}};
        vector<Mat> out;
        for(int i=(mask-1)&mask;i;i=(i-1)&mask)if(i&(mask&-mask)){
            for(auto t1:trees(i))for(auto t2:trees(mask^i)){
                Mat t=t1;t.insert(t.end(),t2.begin(),t2.end());
                t.push_back(mask);out.push_back(move(t));
            }
        }
        return out;
    }
    Family(int num){
        assert(num>=0&&num<33);
        t[4]=unit(3);t[5]=unit(4);
        bool same=num>=31;
        int zero=12;
        int tree=0;
        if(num<15){
            zero=60;
            tree=num;
        }else if(num<27){
            int l=(num-15)/6+4;
            int r=9-l;
            zero|=1<<r;
            tree=(num-15)%3;
            if((num-15)%6>=3){
                u[l]=fresh();v[l]=fresh();
                tau[l]=W+u[l]+v[l];
            }else{
                tau[l]=fresh();
                W=W+tau[l];
            }
        }else if(num==27){
            // two shallow groups, both orderings are supplied by interchanging 4,5
            tau[4]=fresh();tau[5]=tau[4]+fresh();
            W=W+tau[5];
        }else if(num==28||num==29){
            int l=num==28?4:5;
            int h=9-l;
            tau[l]=fresh();
            W=W+tau[l];
            u[h]=fresh();v[h]=fresh();tau[h]=W+u[h]+v[h];
        }else if(num==30){
            for(int i:{4,5}){
                u[i]=fresh();v[i]=fresh();
                tau[i]=W+u[i]+v[i];
            }
        }else if(num==31){
            tau[4]=tau[5]=fresh();
            W=W+tau[4];
        }else{
            u[4]=u[5]=fresh();
            v[4]=v[5]=fresh();
            tau[4]=tau[5]=W+u[4]+v[4];
        }
        exact[slot(0,1)]={A+B+W};
        for(int i=2;i<6;i++){
            c[i]=t[i]+tau[i];
            exact[slot(0,i)]={A+c[i]-u[i]};
            exact[slot(1,i)]={B+c[i]-v[i]};
            for(int j=2;j<i;j++){
                Linear h=t[i]+t[j];
                auto& a=exact[slot(i,j)];
                if(i==5&&j==4&&num>=27){
                    if(num==30){
                        for(int x:{4,5})for(int y:{4,5})a.push_back(h+W+u[x]+v[y]);
                    }else a.push_back(h+tau[num==29?5:4]);
                }else a.push_back(h);
            }
        }
        auto layouts=trees(zero);
        for(auto cluster:layouts.at(tree))diagonal(cluster);
        if(same)diagonal(48);
        set<Caps> distinct;
        for(int mask=3;mask<=all;mask++)if(ones(mask)>=2){
            set<Linear> cs;
            for(int i=0;i<6;i++)if(mask>>i&1)for(int j=0;j<i;j++)if(mask>>j&1)
                for(auto& f:exact[slot(i,j)])cs.insert(f);
            for(auto& f:cs){
                for(int x:f)assert(0<=x&&x<=3);
                bool redundant=false;
                for(auto& g:cs)if(g!=f){
                    bool weak=true;
                    for(int i=0;i<dim;i++)if(g[i]>f[i]){weak=false;break;}
                    if(weak){redundant=true;break;}
                }
                if(!redundant)upper[mask].push_back(f);
            }
            if(upper[mask].size()>1)distinct.insert(upper[mask]);
        }
        families.assign(distinct.begin(),distinct.end());
    }
};
} // namespace th6
