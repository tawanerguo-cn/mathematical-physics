// QED q qbar 3g measurement. Two unobserved light-cone rows scaled to 1.
// For PP: (r,l) order u, (w,d) order v. For PG: (r,l) order u3/u2 vs
// the normalized angular odds t/(1-t), or r=(1-t)/t*e/z on the second half.
// All four radial axes have dlog measure and rates 2,1,2,1.
#include <cmath>
#include <algorithm>
#include <array>
#include "v20purespin.hpp"
#ifdef _WIN32
#define API extern "C" __declspec(dllexport)
#else
#define API extern "C"
#endif
namespace pureint {
#ifdef FAST
using T=double;
#else
using T=long double;
#endif
using std::log;
using std::sqrt;
using std::expm1;
using std::log1p;
using std::array;
constexpr int perm[][3]={{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}};
inline T sq(T x){return x*x;}
inline T cu(T x){return x*x*x;}
inline T edge(T u,T v,T a,T b,T c,T s,T d,T t){
    T x=sqrt(u*b),y=sqrt(v*a);return sq(d*x-c*y)+sq(t*x-s*y);
}
struct Jet{
    T v[5]={};
    inline void add(T x,T y){v[0]+=x;v[1]+=x*y;x*=y*y/2;v[2]+=x;x*=y/3;v[3]+=x;v[4]+=x*y/4;}
    inline Jet times(const double*w)const{
        Jet out;
        for(int i=0;i<5;i++)for(int j=0;j+i<5;j++)out.v[i+j]+=v[i]*w[j];
        return out;
    }
    inline void accum(const Jet&x){for(int i=0;i<5;i++)v[i]+=x.v[i];}
};
struct Event {
    T r,l,w,d,z,e,f,u[3],v[3],c[3],s[3],wt,R,reg,H,B,A,t,W,C;
    int chart;bool pg,root;T v1,v2;
    Event(int code,T z,T r,T l,T w,T d):r(r),l(l),w(w),d(d),z(z),e(1-z),chart(code>=12?code-6:code),pg(code>=6),root(code>=12){
        f=T(1)/(2*z*z*e);
        c[0]=1;s[0]=0;
        if(!pg){
            T a=1/(1+r+r*l),b=1/(1+w+w*d);
            u[0]=a;u[1]=r*a;u[2]=l*u[1];
            const int* q=perm[chart];
            v[q[0]]=b;v[q[1]]=w*b;v[q[2]]=d*v[q[1]];
            wt=6*f;R=cu(a*b);
        }else{
            int h=(chart-6)/2,j=1+(chart&1);
            T a=(root?1:w)/(1+d);v[j]=a;v[3-j]=a*d;
            v1=v[1];v2=v[2];
            B=1-w;
            T g=h==2?l:r*(h==0?l:1);
            T b=1/(1+g);u[1]=b;u[2]=b*g;
            wt=12*f/B;
            if(h==2){
                T q=z/e*r;W=q/(1+q);t=1/(1+q);
                R=z*z/(e*e)*cu(t);
            }else{
                T q=e/z*r*(h==0?1:l);t=q/(1+q);W=1/(1+q);
                R=e/z;
            }
            R*=sq(b/(1+d));
        }
    }
    inline void angles(T c1,T s1,T c2,T s2,Jet&out,const double*p,int np,T wp){
        c[1]=c1;s[1]=s1;c[2]=c2;s[2]=s2;
        T ar,jac=1,ww=1;
        if(!pg){
            T x=sqrt(u[0]*v[0]),y=sqrt(u[1]*v[1]),g=sqrt(u[2]*v[2]);
            T b=sq(x+y*c1+g*c2)+sq(y*s1+g*s2);
            if(b<=e)return;
            ar=(b-e)/e;
            H=z*(1+ar);
            reg=R/cu(H);
        }else if(root){
            T x=sqrt(u[1]*v1),y=sqrt(u[2]*v2),h=x*c1+y*c2;
            T h2=h*h+sq(x*s1+y*s2);
            T a=W*h2,b=z*sqrt(t*W)*h,g=a-2*b-(W-z);
            if(g<=0)return;
            T disc=sqrt(b*b+a*(W-z));
            T lo=b>0?(disc+b)/a:(W-z)/(disc-b);
            T width=g/(a-b+disc);
            T y0=lo+width*w;
            ww=y0*y0;B=width*(1-w)*(1+y0);
            v[1]=ww*v1;v[2]=ww*v2;
            jac=2*width/y0;
            C=1-2*sqrt(t*W)*h*y0;
            ar=width*w*(2*disc+a*width*w)/(e*C);
            T t0=z*(1+ar)*C;
            H=t0/W;
            reg=R*ww*ww*cu(W/t0);
        }else{
            T x=sqrt(u[1]*v[1]),y=sqrt(u[2]*v[2]);
            T h=x*c1+y*c2;
            C=1-2*sqrt(t*W)*h;
            T E=B+edge(u[1],v[1],u[2],v[2],c1,s1,c2,s2);
            ar=(z*C-E*W)/(e*C);
            if(ar<=0)return;
            T t0=z*(1+ar)*C;
            H=t0/W;
            // rho0 rho1 rho2 = u1 u2 v1 v2 (exp(p logM)-1)^2 t W^2 / t0^3
            reg=R/cu(t0);
            if(chart<10)reg*=cu(W);
        }
        T lm=log1p(ar);
        T lf=lm*(root?12*f/B:wt)*wp*jac/cu(H);
        for(int i=0;i<np;i++){
            const double* r0=p+7*i;
            T a=expm1(lm*r0[0]),b=expm1(lm*(1-r0[0]));
            T q=reg;
            if(pg){
                A=C*a/W;
                u[0]=t*b/W;v[0]=b;
                q*=b*b;
            }else{A=a;B=b;}
            T val=purespin::tree(A,B,u,v,c,s);
            Jet term;
            term.add(val*lf,log(q)-r0[1]);
            out.accum(term.times(r0+2));
        }
    }
};

struct Rule {
    T z;
    int chart,ns[4],np,na;
    const double *r[4],*p,*angles;
    T y[4];
    Jet rec(int j){
        Jet out;
        if(j<4){
            const double*q=r[j];
            for(int i=0;i<ns[j];i++,q+=6){
                y[j]=q[0];
                out.accum(rec(j+1).times(q+1));
            }
        }else{
            Event f(chart,z,y[0],y[1],y[2],y[3]);
            for(int k=0;k<na;k++){
                const double*a=angles+5*k;
                f.angles(a[0],a[1],a[2],a[3],out,p,np,a[4]);
            }
        }
        return out;
    }
};
API void tensor(double z,int chart,const int *ns,const double*rad,int np,const double*p,int na,const double*a,double*out) {
    Rule R;R.z=z;R.chart=chart;R.np=np;R.na=na;R.p=p;R.angles=a;
    for(int i=0;i<4;i++){R.r[i]=rad;R.ns[i]=ns[i];rad+=6*ns[i];}
    Jet t=R.rec(0);
    for(int j=0;j<5;j++)out[j]=double(t.v[j]);
}
API void point(double z,int chart,int n,const double*data,double*out) {
    for(int k=0;k<n;k++,data+=7,out+=5){
        Event f(chart,z,data[0],data[1],data[2],data[3]);
        double p[7]={data[4],0,1,0,0,0,0};
        Jet r;
        f.angles(std::cos(T(data[5])),std::sin(T(data[5])),std::cos(T(data[6])),std::sin(T(data[6])),r,p,1,1);
        for(int i=0;i<5;i++)out[i]=r.v[i];
    }
}
}
