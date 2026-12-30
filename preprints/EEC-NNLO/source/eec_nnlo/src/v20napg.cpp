#include <quadmath.h>
#include <cmath>
#include <cstring>
#ifdef QUAD
using F=__float128;
#define sq sqrtq
#define lg logq
#define lg1 log1pq
#else
using F=long double;
#define sq sqrtl
#define lg logl
#define lg1 log1pl
#endif
// TABLES
static void coeffs(F Z[4][5][5], F A,F B,F m,F W,F h) {
  F p[8][13],base[]={A,B,m,W,h,B+m,B+W};
  for(int i=0;i<7;++i) {
    p[i][0]=1;
    for(int j=1;j<=12;++j) p[i][j]=p[i][j-1]*base[i];
  }
  const item* u=terms;
  for(const row& x :tab){
    F v=0;
    for(int n=0;n<x.length;++n,++u){
      v+=u->q*p[0][u->a]*p[1][u->b]*p[2][u->m]*p[3][u->w]*p[4][u->h];
    }
    F d=x.den;
    for(int i=0;i<7;++i)d*=p[i][x.p[i]];
    Z[x.k][x.l][x.n]=v/d;
  }
}
// Taylor coefficients of Phi(chi)=atanh(sqrt(1-chi))/sqrt(1-chi).
// Also return the coefficients of the explicit log(chi) on a singular sector.
static void phi(F x,F* q,F* ql,int n,bool singular){
  F u=1-x;
  if(u<F(0.02)){
    for(int i=0;i<=n;++i){
      F v=0,z=1;
      for(int k=0;k<24;++k){
        v+=z/(2*(k+i)+1);
        z*=u*(k+i+1)/(k+1);
      }
      q[i]=i%2?-v:v;
    }
  }else{
    F t=sq(u);
    q[0]=(lg1(t)-lg(x)/2)/t;
    F e=1;
    for(int i=0;i<n;++i){
      e/=-x;
      q[i+1]=((2*i+1)*q[i]+e)/(2*(i+1)*u);
    }
  }
  if(singular){
    ql[0]=-1/(2*sq(u));
    for(int i=0;i<n;++i) ql[i+1]=(2*i+1)*ql[i]/(2*(i+1)*u);
  }
}
static inline void mul(const F* a,const F* b,F* c,int n){
  for(int i=0;i<n;i++){
    F x=a[0]*b[i];
    for(int j=1;j<=i;j++)x+=a[j]*b[i-j];
    c[i]=x;
  }
}
static void eval(const F* q,const F* x,F* v,int n,bool deriv=false){
  v[0]=deriv?q[1]:q[0];
  if(n>1)v[1]=(deriv?2*q[2]:q[1])*x[1];
  if(n>2)v[2]=(deriv?2*q[2]:q[1])*x[2]+(deriv?3*q[3]:q[2])*x[1]*x[1];
  if(n>3)v[3]=(deriv?2*q[2]:q[1])*x[3]+(deriv?3*q[3]:q[2])*2*x[1]*x[2]+(deriv?4*q[4]:q[3])*x[1]*x[1]*x[1];
}
// Compute J_ij=<L^-i (y+v)^-j> from derivatives of the scalar J_11.
// Arguments a,d are mean and determinant of L, b,e those of y+v.
static void mixed(F a,F d,F b,F e,F c,const F* f,const F* g,int n,F& res,F& log,bool active,F* stat){
  F p[4],p2[4],X[4],E[4]={e,-2*b,1,0};
  p[0]=1/c;
  for(int i=1;i<n;++i)p[i]=p[i-1]*(a/c);
  mul(p,p,p2,n);
  mul(E,p2,X,n);
  for(int i=0;i<n;++i)X[i]*=d;
  F Q[5],L[5];
  phi(X[0],Q,L,n-1+int(g!=nullptr),active);
  if(active&&X[0]>*stat)*stat=X[0];
  F K[4];if(g){
    F D[4]={b,-1,0,0},U[4],V[4];
    mul(D,p2,U,n);
    for(int i=0;i<n;++i)V[i]=2*(U[i]-a/d*p[i]);
    mul(X,V,K,n);
  }
  for(int h=0;h<=int(active);++h){
    F q[4],J[4];eval(h?L:Q,X,q,n);mul(p,q,J,n);
    F y=0;
    for(int i=0;i<n;++i)y+=J[i]*f[i+1];
    if(g){
      F D[4]={b,-1,0,0},A[4],B[4];
      mul(p,J,B,n);mul(D,B,A,n);
      eval(h?L:Q,X,q,n,true);mul(q,K,B,n);
      for(int i=0;i<n;++i)y+=(A[i]+B[i])*g[i+1];
    }
    (h?log:res)+=y;
  }
}
static void calc(const double* data,const double* rates,double* out){
  F A=data[0],B=data[1],m=data[2],W=data[3],h=data[4],r=data[5];
  if(h<r)r=1-h;else h=1-r;
  F T=A+B+m+W;
  F C[4][5][5]={};
  coeffs(C,A,B,m,W,h);
  F va=A+h*m, vb=h*(A+m), b=B*(1+h)/2;
  F a=(va+vb)/2, a2=a+W+b;
  F d=va*vb, D=h*(h*T+r*(A+B+W))*T+r*W*T; // when T!=1: d4=(h*T+r*W)(h*T+r*(A+B+W))+r^2*m*W
  F c=(B*(vb+h*va)+r*r*m*W)/2, c2=c+h*B*B+W*b;
  F L=va-r*m*W/B;
  F value=C[0][0][0]+C[3][0][0]/D;
  F logs[11]={};
  F stat=0;
  for(int k=0;k<2;++k){
    F mu=k?a2:a,det=k?D:d;
    F l=k?L+B+W:L;
    F q[1],ql[1]={};
    phi(det/(mu*mu),q,ql,0,rates[k]!=0);
    F cf=-C[k+1][1][1]/(r*B*l);
    value+=cf*lg(l*l/det);logs[k]-=cf;
    F u=k?(A*B+B*B-2*m*W)/((A+B)*(A+B)-4*m*W):(A*B-2*m*W)/(A*A);
    F coeff=(C[k+1][0][0]+C[k+1][0][1]*(b-u*mu))/mu;
    value+=coeff*q[0]+u*C[k+1][0][1];
    logs[k]+=coeff*ql[0];
  }
  for(int j=0;j<3;++j){
    F v=j==0?0:(j==1?m*h:W);
    int i=2+j*3;
    F low=B*h+v,high=B+v,e=low*high;
    if(j!=2){
      F* q=C[0][j+2];
      F p=q[1]/(r*B);
      value+=p*lg(high/low)+q[2]/e;logs[i]-=p;
      if(j==0)value+=q[3]*(b+v)/(e*e)+q[4]*(4*(b+v)*(b+v)-e)/(3*e*e*e);
    }
    if(j!=1)mixed(a,d,b+v,e,c+a*v,C[1][j+2],nullptr,j==0?3:1,value,logs[i+1],rates[i+1]!=0,&stat);
    mixed(a2,D,b+v,e,c2+a2*v,C[2][j+2],j==2?nullptr:C[3][j+2],j==0?4:(j==1?2:1),
          value,logs[i+2],rates[i+2]!=0,&stat);
  }
  out[0]=double(value);
  for(int k=0;k<3;++k){
    F v=0;
    for(int j=0;j<11;++j)if(rates[11*(k+1)+j])v+=logs[j]*F(rates[11*(k+1)+j]);
    out[k+1]=double(v);
  }
  out[4]=double(stat);
}
extern "C" void batch(int n,const double* a,const double* rates,double* out){
  for(int i=0;i<n;++i)calc(a+6*i,rates,out+5*i);
}
