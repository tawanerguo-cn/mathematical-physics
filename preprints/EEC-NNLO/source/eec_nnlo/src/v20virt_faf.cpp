// SPDX-License-Identifier: GPL-3.0-or-later
#include <cmath>
#include <algorithm>
#include <array>
#ifdef QUAD
#include <quadmath.h>
using T=__float128;
inline T ln(T x){return logq(x);}
#else
using T=long double;
inline T ln(T x){return logl(x);}
#endif
using S=std::array<T,6>;
inline T sq(T x){return x*x;}
#include "v4b_poly.hpp"
#include "kernels.hpp"
extern "C" {
  void afset_(T*);
  void afget_(int*,int*,int*,int*,T*,T*);
}
constexpr int pairs[6][4]={{0,1,2,3},{2,3,0,1},{0,2,1,3},{1,3,0,2},{0,3,1,2},{1,2,0,3}};
constexpr int idx[4][4]={{-1,0,1,2},{0,-1,3,4},{1,3,-1,5},{2,4,5,-1}};
S row(S s){
  afset_(s.data());
  T u=0,v=0,r=0,x=0,lg=0,lq=0,ff=0,nf=0;
  const T zeta=ln(T(1))+T(1.6449340668482264364724151666460251892L);
  for(auto &o:pairs){
    int i=o[0],j=o[1],k=o[2],m=o[3];
    T a=s[idx[i][j]],b=s[idx[i][k]],c=s[idx[i][m]],d=s[idx[j][k]],e=s[idx[j][m]],f=s[idx[k][m]];
    T D[4]={},A[4]={},F[4]={},z=b*e-c*d;
    tree3(a,b,c,d,e,f,z,D);
    gg(a,b,c,d,e,f,z,F,A);
    u+=F[0];v+=A[0];
    T d0=D[0];
    r+=d0*(T(31)/9-T(11)*ln(f)/3);
    ff+=d0*(6*ln(f)+26-8*zeta);
    nf+=d0*(4*ln(f)/3-T(20)/9);
    for(int k0=0;k0<2;k0++){
      int p=1<<i,q=1<<j,g=1<<k,h=1<<m;
      S E={a,b,c,d,e,f},U;
      afget_(&p,&q,&g,&h,E.data(),U.data());
      T t=U[0];
      x+=t*(T(5)/9-ln(f)/3);
      ff-=2*t*(T(5)/9-ln(f)/3);
      std::swap(k,m);std::swap(b,c);std::swap(d,e);
      lg+=U[1]/32;
      lq+=(U[3]-U[2])/64;
      ff+=U[2]/32;
    }
  }
  return {v,r,x,ff-T(46)/9*u,lg+lq+r+x-T(46)/9*v,nf};
}
#ifdef _WIN32
#define EXP __declspec(dllexport)
#else
#define EXP
#endif
extern "C" EXP void faf(int n,const double *s,double *v){
  for(int k=0;k<n;k++,s+=6,v+=6){
    S z=row({T(s[0]),T(s[1]),T(s[2]),T(s[3]),T(s[4]),T(s[5])});
    for(int j=0;j<6;j++)v[j]=double(z[j]);
  }
}
