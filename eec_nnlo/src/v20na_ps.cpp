#include <cmath>
#include <quadmath.h>
#ifdef _WIN32
#define API extern "C" __declspec(dllexport)
#else
#define API extern "C"
#endif
#ifdef QUAD
using T=__float128;
#define LOG logq
#define SQRT sqrtq
#define LOG1 log1pq
#else
using T=long double;
#define LOG logl
#define SQRT sqrtl
#define LOG1 log1pl
#endif
static T z[/*N*/];
static inline T sq(T x){return x*x;}
static inline T phi(T w,T*wd=nullptr){
  T d=1-w;
  if(d<0.015625L){
    T f=0,u=0;
    for(int k=20;k>=0;k--){f=f*d+T(1)/(2*k+1);u=u*d-T(1)/((2*k+1)*(2*k+3));}
    if(wd)*wd=u;
    return f;
  }
  T r=SQRT(d);
  T f=(LOG1(r)-LOG(w)/2)/r;
  if(wd)*wd=(w*f-1)/(2*d);
  return f;
}
static inline T single(T a,T d){return phi(d/(a*a))/a;}
static inline T nullpair(T a,T b,T c){return LOG(c/(2*a*b))/c;}
static inline T light1(T a,T b,T c,T d){return LOG(sq(c/a)/d)/(2*c);}
static inline T light2(T a,T b,T c,T d){return ((LOG(sq(c/a)/d)-2)*a/c+2*b/d)/(2*c);}
static inline T heavy1(T a,T b,T c,T d,T e){return phi(d*e/(c*c))/c;}
static inline T heavy2(T a,T b,T c,T d,T e){
  T t;T q=phi(d*e/(c*c),&t);
  return (b*q+2*t*(b-a*c/d))/(c*c);
}

static void prep(T X,T A,T B,T s,T v){
  /*P*/
}
static T leaf(T X,T A,T B,T s,T v,T C,T F,bool takepoly){
  /*Q*/
  /*E*/
}
static inline T value(T X,T A,T B,T s,T v,T C,T F){
  return leaf(X,A,B,s,v,C,F,true)+leaf(X,A,B,s,v,-C,-F,false);
}
API void sphere(int n,double*data,double*out){
 for(int j=0;j<n;j++,data+=7){
   T X=data[0],A=data[1],B=data[2],s=data[3],v=data[4],C=data[5],F=data[6];
   prep(X,A,B,s,v);
   *out++=(double)value(X,A,B,s,v,C,F);
 }
}
API void rings(int n,int m,double*data,double*cs,double*ws,double*out){
 for(int j=0;j<n;j++,data+=10){
   T S=data[0],I=data[1],J=data[2],s=data[3],l=data[4],Y=data[5],Z=data[6],p=data[7],q=data[8],h=data[9];
   T X=(1-l)*S,A=(1-l)*I,B=J+l*I,v=S*l;
   prep(X,A,B,s,v);
   T u=0;
   for(int i=0;i<m;i++){
     T y=Y+Z*cs[i];
     T C=(1-l)*(p*y-I),F=(q+l*p)*y-2*s-B;
     u+=ws[i]*y*y*value(X,A,B,s,v,C,F);
   }
   *out++=(double)(u*h*s*v*sq(1-l));
 }
}
