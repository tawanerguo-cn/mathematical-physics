// Direct real-axis check of the compressed single-soft formula.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <vector>
#ifdef _WIN32
#define EXPORT extern "C" __declspec(dllexport)
#else
#define EXPORT extern "C"
#endif
namespace compact {
using T=double;
#include "v20np5fa_n4.hpp"
using std::abs;using std::sqrt;using std::log;using std::log1p;using std::exp;using std::expm1;
constexpr T pi=3.14159265358979323846,zeta2=1.64493406684822643647,zeta3=1.2020569031595942854;
struct Value {T b=0,c=0;};
struct Grid {int n;const T *x,*w;};
struct Axis{
    int m,n,k,h,l,r;
    bool gluon(int a)const{return a==1||a==2;}
};
struct Four{
    Axis d;
    T z,p,q,c,del;
    Four(Axis a,T z,T t,T cosine):d(a),z(z){
        T u=t*t,delta[4]{};
        int other=6-d.h-d.l-d.r;
        delta[d.l]=u;
        delta[other]=u+2*t*cosine*(other==d.k?-1:1);
        p=delta[d.n]+(d.n!=d.l);q=delta[d.m]+(d.m!=d.l);c=delta[d.k]+(d.k!=d.l);
        if(d.gluon(d.h)&&d.gluon(d.l))del=delta[0]-delta[3];
        else del=0;
    }
    inline T insertion(T X)const{
        if(d.k!=d.l&&d.k!=d.r)return 0;
        const T a=1+2*X;
        T b,c,e;
        if(a<80){
            b=atan(1/sqrt(a))/sqrt(a);
            c=1-a*b;e=1./3-a*c;
        }else{
            b=c=e=0;
            for(int l=8;l>=0;l--){
                b=(1./(2*l+1)-b)/a;
                c=(1./(2*l+3)-c)/a;
                e=(1./(2*l+5)-e)/a;
            }
        }
        return X/2*(d.gluon(d.k)?9*b+6*c+e:5*b+3*c);
    }
    inline Value eval(T R,Grid ray,bool pair=false)const{
        T U=1+R*q,V=1+R*p;
        T D=z-R*c/(U*V);
        if(D<=0)return {};
        T L=log1p(D/(1-z)),H=z*U*V*(1+D/(1-z));
        T jac=L/(2*z*z*(1-z)*H*H*H*(1+R*R*p*q));
        T common=(d.gluon(d.h)?2*log(R):0)-3*log(H);
        T lm=d.gluon(d.m)?2:0,ln=d.gluon(d.n)?2:0;
        if(pair){
            lm=(d.m==d.l||d.m==d.r)?(d.gluon(d.m)?4:2):0;
            ln=(d.n==d.l||d.n==d.r)?(d.gluon(d.n)?4:2):0;
            common=-31./6-insertion(R*R*p*q);
        }
        T A=0,B=0;
        for(int t=0;t<ray.n;t++){
            T m=V*expm1(ray.x[t]*L),n=U*expm1(ray.x[ray.n+t]*L);
            T s[4][4];
            s[d.m][d.n]=s[d.n][d.m]=m*n;
            s[d.m][d.k]=s[d.k][d.m]=m;
            s[d.n][d.k]=s[d.k][d.n]=n;
            s[d.h][d.m]=s[d.m][d.h]=R*q*m;
            s[d.h][d.n]=s[d.n][d.h]=R*p*n;
            s[d.h][d.k]=s[d.k][d.h]=R*c;
            const T a=s[0][3],b=s[0][1],e=s[2][3],f=s[1][2];
            const T Z=del==0?b*e-s[0][2]*s[1][3]:R*m*n*del;
            const T F=ray.w[t]*a*n4(a,b,s[0][2],s[1][3],e,f,Z);
            A+=F;
            B+=F*(lm*log(m)+ln*log(n));
        }
        return {A*jac,(B+common*A)*jac};
    }
};
struct Weights{
    T n,d,D,j,H,constant;
    Weights(const int* c):n(c[0]),d(c[1]),D(c[4]),j(c[2]),H(c[6]){
        const T x=-3*zeta3/4+zeta2*log(2.);
        const T y=zeta3/4-zeta2*(1-log(2.))+zeta2*zeta2/12;
        constant=(H+c[8])*x-(3+c[7])*y/2.-c[9]*zeta3;
    }
};
template<class F>inline void radial(T a,T b,Grid g,F f){
    if(a==b)return;
    if(a==0)for(int i=0;i<g.n;i++){
        T u=g.x[i];f(b*u*u,2*g.w[i]/u);
    }
    else if(b<0)for(int i=0;i<g.n;i++){
        T u=g.x[i];f(a/(u*u),2*g.w[i]/u);
    }
    else{
        T L=log(b/a);
        for(int i=0;i<g.n;i++)f(a*exp(g.x[i]*L),L*g.w[i]);
    }
}
struct Rule{
    Grid ang,energy,ray;
    bool pair=false;
    inline Value point(const Four&F,const Four&G,const Weights&B,T t)const{
        const T u=t*t,L=2*log(t),g=log1p(u)-zeta2*u/((1+u)*(1+u));
        const T A=3*g-B.n*L,extra=2*(B.D*g-B.d*L);
        const T C=-B.j*L*L/2+B.H*g*L-1.5*g*g;
        T split[7]={0,1};
        int k=2;
        const T z=F.z;
        if(F.d.l!=F.d.k)split[k++]=z/(1-z);
        T b=F.c-z*(F.p+F.q),d=b*b-4*z*z*F.p*F.q;
        if(b>0&&d>0){
            T lo=2*z/(b+sqrt(d));
            split[k++]=lo;
            split[k++]=1/(lo*F.p*F.q);
        }
        std::sort(split,split+k);split[k]=-1;
        T pole=0,finite=0;
        for(int i=1;i<=k;i++)radial(split[i-1],split[i],energy,[&](T R,T w){
            const auto X=F.eval(R,ray,pair),Y=G.eval(R,ray,pair);
            const T s=X.b-Y.b,c=X.c-Y.c;
            const T lr=-log1p(1/R);
            if(pair){
                pole+=w*g*c;
                finite-=w*g*2*B.D*lr*s;
            }else{
                pole+=w*A*s;
                finite+=w*(A*c+(extra*lr+C)*s);
            }
        });
        return {pole,finite};
    }
    inline T edge(const Four&G,const Weights&B)const{
        const T sub=G.d.gluon(G.d.h)?G.eval(1e-32,ray).b:0;
        T b=G.d.l==G.d.k?1:G.z/(1-G.z);
        T value=0;
        auto term=[&](T R,T w){value+=w*(G.eval(R,ray).b-sub/(1+R));};
        radial(0,b,energy,term);
        radial(b,-1,energy,term);
        return B.constant*value;
    }
    inline Value run(T z,const Axis&a,const Weights&W)const{
        // t=sqrt(u). Thresholds solve |p-q|=sqrt(z)(|p|+|q|).
        T m=sqrt(z),c[4]={0,1};int n=2;
        int type=(a.l==a.k?2:a.r==a.k?1:0);
        if(!type)c[n++]=(1-m)/(1+m);
        if(type==1&&m>1./3)c[n++]=(1-m)/(2*m);
        if(type==2){
            if(m<1./3)c[n++]=2*m/(1-m);
            c[n++]=2*m/(1+m);
        }
        std::sort(c,c+n);
        Four G(a,z,1e-15,sqrt(.5));
        T pole=0,finite=pair?0:edge(G,W);
        for(int i=1;i<n;i++)for(int j=0;j<ang.n;j++){
            const T u=ang.x[j],w=ang.w[j];
            T x=sin(pi*u/2);
            T t=c[i-1]+(c[i]-c[i-1])*x*x;
            T jac=(c[i]-c[i-1])*pi*sin(pi*u)*w/t;
            T cut=type==0?(1+t*t-z*(1+t)*(1+t))/(2*t):
                (type==1?((1/m-t)*(1/m-t)-1-t*t)/(2*t):
                (t<=m?-1:((t/m-1)*(t/m-1)-1-t*t)/(2*t)));
            T turn[]={0,acos(std::clamp(cut,-1.,1.)),pi};
            for(int k=0;k<2;k++)if(turn[k+1]>turn[k]){
                for(int l=0;l<ang.n;l++){
                    T q=ang.x[l];
                    T D=turn[k+1]-turn[k];
                    T phi=turn[k+1]-D*q*q;
                    Four F(a,z,t,cos(phi));
                    const auto r=point(F,G,W,t);
                    T a0=jac*(2*q*D/pi)*ang.w[l];
                    pole+=r.b*a0;finite+=r.c*a0;
                }
            }
        }
        return {pole,finite};
    }
};
EXPORT void ck13(double z,const int*legs,int count,const double*g,int a,int b,int c,double*out){
    Rule engine{{a,g,g+a},{b,g+2*a,g+2*a+b},{c,g+2*a+2*b,g+2*a+2*b+2*c}};
    for(int i=0;i<count;i++,legs+=16,out+=2){
        Axis row{legs[0],legs[1],legs[2],legs[3],legs[4],legs[5]};
        auto v=engine.run(z,row,Weights(legs+6));
        out[0]=2*v.b;out[1]=2*v.c;
    }
}
EXPORT void ckedge(double z,const int*legs,int count,const double*g,int a,int b,int c,double*out){
    Rule engine{{a,g,g+a},{b,g+2*a,g+2*a+b},{c,g+2*a+2*b,g+2*a+2*b+2*c}};
    for(int i=0;i<count;i++,legs+=16){
        Axis row{legs[0],legs[1],legs[2],legs[3],legs[4],legs[5]};
        Weights W(legs+6);W.constant=1;
        out[i]=2*engine.edge(Four(row,z,1e-15,sqrt(.5)),W);
    }
}
EXPORT void ckpair(double z,const int*legs,int count,const double*g,int a,int b,int c,double*out){
    Rule engine{{a,g,g+a},{b,g+2*a,g+2*a+b},{c,g+2*a+2*b,g+2*a+2*b+2*c},true};
    for(int i=0;i<count;i++,legs+=16,out+=2){
        Axis row{legs[0],legs[1],legs[2],legs[3],legs[4],legs[5]};
        auto v=engine.run(z,row,Weights(legs+6));
        out[0]=2*v.b;out[1]=2*v.c;
    }
}
}
