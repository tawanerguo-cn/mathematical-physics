#pragma once
#include "theta6_blocks.hpp"
namespace th6 {
constexpr int width=32;
using Eq=array<int,width>;
struct Echelon {
    int rank=0;
    Eq row[width]{};
    void add(Eq v,int d){
        assert(d<=width);
        for(int i=0;i<d;i++)if(v[i]){
            if(!row[i][i]){row[i]=v;rank++;return;}
            int x=v[i],y=row[i][i],g=gcd(x,y);
            x/=g;y/=g;
            LL z[width],h=0;
            for(int j=i+1;j<d;j++){
                z[j]=LL(y)*v[j]-LL(x)*row[i][j];
                h=gcd(h,z[j]);
            }
            if(!h)return;
            v[i]=0;
            for(int j=i+1;j<d;j++){
                auto a=z[j]/h;
                assert(abs(a)<100000000);
                v[j]=int(a);
            }
        }
    }
};
using VecD=array<int,10>;
struct Tables {
    vector<int> us;
    vector<pair<int,int>> fs;
    int size;
    explicit Tables(const Block& b):size(b.size){
        for(int i=0;i<size;i++)for(int j=0;j<i;j++)if(b.path_of[i]!=b.path_of[j])
            us.push_back((1<<i)|(1<<j));
        for(auto t:b.terms){
            if(t.group==3)fs.emplace_back(t.gap,t.mask);
            else for(int k=0;k<size;k++)if(t.group!=b.path_of[k])
                fs.emplace_back(t.gap|(1<<k),t.mask);
        }
    }
    static int value(int mask,const VecD& d){
        int sum=0;
        for(;mask;mask&=mask-1)sum+=d[low(mask)];
        return sum;
    }
    static Eq diff(int mask,int base){
        Eq x{};
        for(;mask;mask&=mask-1)x[low(mask)]++;
        for(;base;base&=base-1)x[low(base)]--;
        return x;
    }
    bool internal(const VecD& d,int maximum,const array<int,64>& caps)const{
        Echelon rows;
        int u=0;
        for(auto term:us){
            int h=value(term,d);
            assert(h<=maximum);
            if(h==maximum){
                if(!u)u=term;
                else rows.add(diff(term,u),size);
            }
        }
        assert(u);
        for(auto [term,mask]:fs){
            int h=value(term,d)-maximum;
            assert(h<=caps[mask]);
            if(h==caps[mask])rows.add(diff(term,u),size);
        }
        return rows.rank==size;
    }
};
} // namespace th6
