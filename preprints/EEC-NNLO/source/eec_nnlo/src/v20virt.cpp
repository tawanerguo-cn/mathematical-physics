// SPDX-License-Identifier: GPL-3.0-or-later
// CDR hard point, stripped F. No integration, cuts or observable in this file.
#include <cmath>
#include <cstdio>
#include <iostream>
#include <iomanip>
#include <array>
#include <cstdlib>
#include <algorithm>
#include <chrono>
#ifdef QUAD
#include <quadmath.h>
using T=__float128;
T Log(T t){return logq(t);}
T getreal(const char*s){return strtoflt128(s,nullptr);}
void show(T t){char v[90];quadmath_snprintf(v,sizeof v,"%.33Qg",t);std::cout<<v<<" ";}
#else
using T=long double;
T Log(T t){return logl(t);}
T getreal(const char*s){return strtold(s,nullptr);}
void show(T t){std::cout<<std::setprecision(18)<<t<<" ";}
#endif
using R=std::array<T,6>;
T sq(T x){return x*x;}
#include "v4b_poly.hpp"
#include "kernels.hpp"
extern "C" {
    void vrsetup_(T*);
    void vrloop_(int*,int*,int*,int*,T*,T*);
}
const T Z=getreal("1.6449340668482264364724151666460251892");
const T qv=T(13)/2-6*Z, gv=T(67)/9-6*Z, pv=-T(23)/9;
R operator+(R a,const R&b){for(int i=0;i<6;i++)a[i]+=b[i];return a;}
R operator-(R a,const R&b){for(int i=0;i<6;i++)a[i]-=b[i];return a;}
R operator*(T c,R a){for(T&x:a)x*=c;return a;}
R convert(T A,T B,T C,T D,T E,T F){
    return {4*C,-2*B-4*C,A+B+C,-4*E,2*(D+E),4*F};
}
void printrow(R t){for(T v:t)show(v);std::cout<<'\n';}
R one(R s,int i,int j,int k,int m,bool verbose=false){
    T y[19]{};
    vrloop_(&i,&j,&k,&m,s.data(),y+1);
    auto [a,b,c,d,e,f]=s;
    T delta0=b*e-c*d;
    T G[4]{},A[4]{},D[4]{},M[4]{};
    gg(a,b,c,d,e,f,delta0,G,A);
    tree3(a,b,c,d,e,f,delta0,D);
    delta(a,b,c,d,e,f,M);
    T u=G[0],v=A[0],h=u+2*v,x=y[15]+y[16],r=D[0];
    T l=Log(f);
    T aa=(y[1]+y[2])/8+6*Z*h+(qv+2*gv)*h/2;
    T bb=-(y[3]+y[4]+y[5]-y[6])/8-(2*u+v)*4*Z-(u+v)*qv-gv*u;
    T cc=y[7]/8+2*Z*u+qv*u/2;
    T bx=(y[10]-y[8])/4+x*(l/3-T(31)/18-4*Z-qv);
    T cx=-(y[8]+y[9])/4+x*(4*Z+qv+3*l/2);
    T dq=y[13]/128+r*(T(31)/18-l/3+4*Z+qv);
    T eq=-(2*y[11]+y[12])/128+r*(-3*l/2-4*Z-qv);
    T ex=x*(T(5)/9-l/3);
    T fq=r*(l/3-T(5)/9);
    R gg0=convert(aa,bb,cc,0,0,0);
    gg0[3]+=2*pv*u;gg0[4]+=2*pv*v+y[14];
    R qq0=convert(0,bx,cx,dq,eq+ex,fq);
    if(verbose){
        printrow({u,v,r,x,M[0],y[14]});
        printrow(gg0);printrow(qq0);
    }
    return gg0+qq0;
}
constexpr int pairs[6][4]={{0,1,2,3},{2,3,0,1},{0,2,1,3},{1,3,0,2},{0,3,1,2},{1,2,0,3}};
constexpr int idx[4][4]={{-1,0,1,2},{0,-1,3,4},{1,3,-1,5},{2,4,5,-1}};
R sym(R s,bool verbose=false){
    vrsetup_(s.data());
    R acc{};
    for(auto &o:pairs){
        int i=o[0],j=o[1],k=o[2],m=o[3];
        R t={s[idx[i][j]],s[idx[i][k]],s[idx[i][m]],s[idx[j][k]],s[idx[j][m]],s[idx[k][m]]};
        for(int n=0;n<2;n++){
            acc=acc+one(t,1<<i,1<<j,1<<k,1<<m,verbose&&i==0&&j==1);
            std::swap(k,m);std::swap(t[1],t[2]);std::swap(t[3],t[4]);
        }
    }
    return T(0.5)*acc; // six times the permutation average
}
R fff(R s){
    T val=0;
    for(auto &o:pairs){
        int i=o[0],j=o[1],k=o[2],m=o[3];
        T a=s[idx[i][j]],b=s[idx[i][k]],c=s[idx[i][m]],d=s[idx[j][k]],e=s[idx[j][m]],f=s[idx[k][m]];
        T D[4]{};
        tree3(a,b,c,d,e,f,b*e-c*d,D);
        val+=D[0]*(4*Log(f)/3-T(20)/9);
    }
    return {0,0,0,0,0,val};
}
#ifndef V20VIRT_LIBRARY
int main(int argc,char**argv){
    std::string x;
    while(std::cin>>x){
        R s{};s[0]=getreal(x.c_str());
        for(int i=1;i<6;i++){std::cin>>x;s[i]=getreal(x.c_str());}
        printrow(argc>1&&std::string(argv[1])=="fff"?fff(s):sym(s,argc>1));
    }
}
#endif



