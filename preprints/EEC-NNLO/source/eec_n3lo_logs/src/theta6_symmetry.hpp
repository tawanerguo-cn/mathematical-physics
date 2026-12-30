#pragma once
#include "theta6_blocks.hpp"
namespace th6 {
using Perm=array<int,6>;
inline int rename_mask(int u,const Perm& p){
    int v=0;
    for(;u;u&=u-1)v|=1<<p[low(u)];
    return v;
}
inline Perm perm(int i){
    Perm p={0,1,2,3,4,5};
    for(int k=0;k<3;k++)if(i>>k&1)swap(p[2*k],p[2*k+1]);
    return p;
}
inline Arms rename_arms(Arms a,const Perm& p){
    for(auto& x:a)for(auto& y:x)y=rename_mask(y,p);
    return canonical(a);
}
inline vector<int> tag(const Family& f,const Perm& p,int col){
    vector<int> out(23);
    out[p[0]]=f.A[col];out[p[1]]=f.B[col];out[2]=f.W[col];out[3]=f.QF[col];
    for(int j=2;j<6;j++)out[2+p[j]]=f.c[j][col];
    for(int j=1;j<6;j++)for(int k=0;k<j;k++)
        for(auto& v:f.exact[slot(j,k)])out[8+slot(p[j],p[k])]+=v[col];
    return out;
}
inline bool maps(const Family& x,const Family& y,Perm p){
    if(x.dim!=y.dim)return false;
    int ip[ND]{};
    int used=0;
    for(int j=0;j<x.dim;j++){
        auto match=tag(x,p,j);
        int k=0;
        while(k<y.dim&&((used>>k&1)||tag(y,perm(0),k)!=match))k++;
        if(k==y.dim)return false;
        ip[j]=k;used|=1<<k;
    }
    // The tag fixes every scalar form. Verify the entire list of upper bounds too.
    for(int j=1;j<6;j++)for(int k=0;k<j;k++){
        Caps left;
        for(auto& l:x.exact[slot(j,k)]){
            Linear v{};
            for(int i=0;i<x.dim;i++)v[ip[i]]=l[i];
            left.push_back(v);
        }
        auto right=y.exact[slot(p[j],p[k])];
        sort(left.begin(),left.end());sort(right.begin(),right.end());
        if(left!=right)return false;
    }
    return true;
}
inline map<int,int> chart_orbits(){
    map<int,int> out;
    vector<Family> families;
    for(int j=0;j<33;j++)families.emplace_back(j);
    for(int j=0;j<33;j++){
        bool repeat=false;
        int stable=0;
        for(int i=0;i<=j&&!repeat;i++)for(int k=0;k<8;k++)
            if(maps(families[j],families[i],perm(k))){
                if(i<j){repeat=true;break;}
                stable|=1<<k;
            }
        if(!repeat){assert(stable&1);out[j]=stable;}
    }
    return out;
}
using Catalog=vector<Arms>;
inline vector<int> smaller(const Catalog& a){
    vector<int> ans;
    for(auto& p:a){
        int mask=0;
        for(int k=1;k<8;k++)if(rename_arms(p,perm(k))<p)mask|=1<<k;
        ans.push_back(mask);
    }
    return ans;
}
} // namespace th6
