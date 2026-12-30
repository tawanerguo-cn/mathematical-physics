#pragma once
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <map>
#include <set>
#include <vector>
using namespace std;
using Z=long long;
constexpr int N=7,H=24,Q=2147483647;
using Row=array<int,H>;
using Word=array<int,N>;
using Group=vector<int>;
int inv(int x){
    if(x==1)return 1;
    Z a=x,y=1;
    for(int q=Q-2;q;q/=2){
        if(q&1)y=y*a%Q;
        a=a*a%Q;
    }
    return int(y);
}
inline int norm(Z x){x%=Q;return int(x<0?x+Q:x);}
struct Basis {
    int r=0;
    Row a[H]{};
    bool add(Row v,int d){
        for(int i=0;i<d;i++){
            int q=v[i];if(!q)continue;
            if(a[i][i]){
                for(int j=i+1;j<d;j++)if(a[i][j])v[j]=norm(v[j]-Z(q)*a[i][j]);
                v[i]=0;
            }else{
                int g=inv(q);
                for(int j=i;j<d;j++)v[j]=norm(Z(g)*v[j]);
                for(int j=0;j<i;j++)if(a[j][i]){
                    int t=a[j][i];
                    for(int k=i;k<d;k++)if(v[k])a[j][k]=norm(a[j][k]-Z(t)*v[k]);
                }
                a[i]=v;
                r++;
                return true;
            }
        }
        return false;
    }
    vector<int> signature(int d)const {
        vector<int> v;
        for(int i=0;i<d;i++)if(a[i][i]){
            v.insert(v.end(),a[i].begin(),a[i].begin()+d);
        }
        return v;
    }
    void absorb(const Basis& b,int d){
        for(int i=0;i<d;i++)if(b.a[i][i])add(b.a[i],d);
    }
};
struct UF{
    int a[N];
    UF(){iota(a,a+N,0);}
    int find(int i){return i==a[i]?i:a[i]=find(a[i]);}
    bool link(int i,int j){
        i=find(i);j=find(j);
        if(i==j)return false;
        a[i]=j;
        return true;
    }
};
