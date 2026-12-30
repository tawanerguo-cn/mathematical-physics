// SPDX-License-Identifier: GPL-3.0-or-later
// Ordered BDK four-quark finite interference from the pinned MCFM Wbb expressions.
#include <cmath>
#include <algorithm>
using R=long double;
static const R pi=acosl(-1);
// SUPPORT
struct Grid{R s[7][7];C a[3][7][7],b[3][7][7];};
R ordered(const Grid&g,const int*p){
  C T[3][2],V[3][2];R s[7][7];
  for(int i=1;i<=4;++i)for(int j=1;j<=4;++j)s[i][j]=g.s[p[i]][p[j]];
  s[5][6]=s[6][5]=1;
// AMPLITUDE
  R total=0;
  for(int i=0;i<2;++i){
    C f=2*V[2][i]-V[0][i]+V[1][i],t=2*T[2][i]-T[0][i]+T[1][i];
    total+=(2*(V[0][i]*bar(T[0][i])+V[1][i]*bar(T[1][i]))+f*bar(t)).x;
  }
  return total;
}
void fill(Grid&g,R a,R U,R V,R c,R s,R t,R k){
  C f[7],h[7];
  R v=sqrtl(V/a),w=sqrtl(a/((1+t*t)*(1+k*k)));
  f[1]=sqrtl(U/a);h[1]=0;f[2]=c*v;h[2]=s*v;
  f[3]=C(1,-t*k)*w;h[3]=C(t,k)*w;
  f[4]=C(-t,k)*w;h[4]=C(1,t*k)*w;
  // Q = R0 R0^dagger, det(R0)=1. Transform all the outgoing spinors
  // by R0^-1, taking Q back to its rest frame.
  const R g22=sqrtl(a+V*s*s/a),g12=V*s*c/(a*g22);
  for(int i=1;i<=4;i++){
    for(int j=i+1;j<=4;++j){
      C u=f[i]*h[j]-f[j]*h[i],v=-bar(u);
      g.s[i][j]=g.s[j][i]=sq(u.x)+sq(u.y);
      for(int d=0;d<3;++d){
        g.a[d][i][j]=u;g.a[d][j][i]=-u;
        g.b[d][i][j]=v;g.b[d][j][i]=-v;
      }
    }
    f[i]=f[i]*g22-h[i]*g12;h[i]=h[i]/g22;
  }
  C I(0,1),P=I/sqrtl(2);
  for(int d=0;d<3;++d){
    f[5]=d==0?I:(d==1?C(0):P);
    f[6]=d==1?I:(d==0?C(0):P);
    h[5]=d==1?I:(d==0?C(0):-P);
    h[6]=d==0?I:(d==1?C(0):P);
    for(int j=5;j<=6;++j)for(int i=1;i<j;++i){
      C u=f[i]*h[j]-f[j]*h[i],v=i==5?-bar(u):bar(u);
      g.a[d][i][j]=u;g.a[d][j][i]=-u;
      g.b[d][i][j]=v;g.b[d][j][i]=-v;
    }
  }
}
void compute(R z,R a,R w,R t,R k,double*ans){
  R H=(1-a)*(1+a),D=sqrtl(1-z+z*a*a);
  R U=H*D*w/((1-w)+D*w),V=H*D*(1-w)/(D*(1-w)+w);
  R c=sqrtl(1-z)/D,s=sqrtl(z)*a/D;
  Grid g={};
  fill(g,a,U,V,c,s,t,k);
  const int O[][7]={{0,1,4,3,2,5,6},{0,2,4,3,1,5,6},{0,3,2,1,4,5,6},{0,3,1,2,4,5,6}};
  const int m[][7]={{0,1,2,3,4,5,6},{0,1,3,2,4,5,6},{0,1,4,2,3,5,6}};
  R block[3]={},absmax=0;
  for(int q=0;q<3;++q){
    for(auto&o:O){
      int p[7]={};
      for(int j=1;j<=6;++j)p[j]=m[q][o[j]];
      R val=ordered(g,p);
      block[q]+=val;
      absmax=std::max(absmax,fabsl(val));
    }
  }
  ans[0]=block[0]/16;ans[1]=(block[1]+block[2])/16;
  ans[2]=block[1]/8;ans[3]=block[2]/8;ans[4]=absmax/16;
}
extern "C" void physical(int n,double z,const double*p,double*out){
  for(int i=0;i<n;++i,p+=4,out+=5)compute(z,p[0],p[1],p[2],p[3],out);
}
