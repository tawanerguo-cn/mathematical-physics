// Mellin endpoint subtraction for the two observed gluons.
#include "v20purespin.hpp"
#include <cmath>
#include <array>
namespace gg {
#ifdef GG_FAST
using T=double;
inline T sqrtl(T x){return std::sqrt(x);}
inline T cosl(T x){return std::cos(x);}
inline T sinl(T x){return std::sin(x);}
inline T tanl(T x){return std::tan(x);}
inline T logl(T x){return std::log(x);}
inline T log1pl(T x){return std::log1p(x);}
inline T expm1l(T x){return std::expm1(x);}
inline T powl(T x,T y){return std::pow(x,y);}
#else
using T=long double;
#endif
using V=std::array<T,4>;
inline T target=T(.5);
inline T normal(){return T(1.5)/(target*target*(1-target));}
constexpr T pi=3.141592653589793238462643383279502884L;
inline T sq(T x){return x*x;}
struct Angular {
    T c[3],s[3],p,dp;
    Angular(const double *r){
        c[0]=cosl(2*pi*r[0]);s[0]=sinl(2*pi*r[0]);
        c[1]=cosl(2*pi*r[1]);s[1]=sinl(2*pi*r[1]);
        c[2]=1;s[2]=0;
        p=sq(sinl(pi*r[2]/2));dp=pi*sinl(pi*r[2])/2;
    }
};
struct Cell { T f=0,l=0; };
inline Cell calc(const Angular &a,int sec,const T *x,T b,bool soft=false){
    const bool same=sec<2;
    T t,r,U,V,q;
    if(sec>=6){
        t=x[0]/2;
        U=x[2];V=x[3];
        if(sec==6){r=x[1]/2;q=1-r;}else{q=x[1]/2;r=1-q;}
    }else if(same){
        t=b*x[0]*((sec&1)?x[1]:1);
        U=x[0]*((sec&1)?1:x[1]);V=x[2];
        r=b;q=1-b;
    }else{
        const int side=sec-2;
        t=x[2]*((side&1)?x[0]:1)/2;
        U=x[2]*((side&1)?1:x[0]);
        q=x[3]*((side&2)?x[1]:1)/2;
        V=x[3]*((side&2)?1:x[1]);
        r=1-q;
    }
    const T coef=soft?(1-U+U*U/2)*(1-V+V*V/2):1;
    if(soft){U=1e-235L;V=1e-235L;}
    const T T0=1-t,A=1-U,B=1-V,E=1-U*V;
    const T c0=1-2*sqrtl(U*V*t*T0)*a.c[0],c1=1-2*sqrtl(U*V*r*q)*a.c[1];
    const T l0=sqrtl(t*q),l1=sqrtl(r*T0);
    const T W=sq(l0*a.c[1]-l1*a.c[0])+sq(l0*a.s[1]-l1*a.s[0]);
    const T Z=W*E/(c0*c1);
    if(Z>=target||W<=0)return {};
    const T logM=log1pl((target-Z)/(1-target));
    const T a0=c1*expm1l(a.p*logM)/W,a1=c0*expm1l((1-a.p)*logM)/W;
    const T u[3]={a0*t,a1*r,U},v[3]={a0*T0,a1*q,V};
    const T H=(target/(1-target))*(1-Z)*c0*c1/W;
    const T N=purespin::tree(A,B,u,v,a.c,a.s);
    const T wt=coef*normal()*logM*a.dp*N/(H*H*H*A*B*T0);
    if(sec>=6){
        const T q1=sec==6?q:r;
        return {2*wt/q1,logl(sq(a0*a1)*T0*q1*U*V/(4*H*H*H))};
    }
    if(same){
        const T k=sq(a0*a1)*T0*b*r*q/(H*H*H);
        return {4*wt/q,logl(k)};
    }
    const T k=sq(a0*a1*x[2]*x[3])*T0*r/(4*H*H*H);
    return {2*wt/r,logl(k)};
}
inline V series(Cell c){
    const T a=c.f,b=a*c.l,d=b*c.l/2;
    return {a,b,d,d*c.l/3};
}
inline V one(const double *u,const Angular &a,int sec,T tiny,T power,int mode){
    const bool same=sec<2;
    const int m=same?3:2;
    const T rate[3]={same?T(2):T(1),1,1};
    T x[4],dx[4],L[3],b=0;
    for(int j=0;j<m;j++){
        x[j]=powl(u[j],power);dx[j]=power/u[j];
        L[j]=rate[j]*logl(x[j]);
    }
    T common=1;
    if(same){
        b=u[3]/2;common=1/u[3];
    }else{
        x[2]=u[2];x[3]=u[3];common=1/(x[2]*x[3]);
    }
    if(mode&1){
        common=1;
        for(int j=same?3:2;j<4;j++){
            T angle=pi*u[j]/2;
            const T w=sq(sinl(angle));
            if(same)b=w/2;else x[j]=w;
            common*=pi/tanl(angle);
        }
    }
    V y[8];
    for(int k=0;k<(1<<m);k++){
        if((mode&6)==6){
            // After collinear subtraction the vanishing faces can be set to zero exactly.
            const int kill[6]={6,4,3,2,1,0};
            if(k&kill[sec]){y[k]={};continue;}
        }
        T v[4]={x[0],x[1],x[2],same?0:x[3]};
        for(int j=0;j<m;j++)if(k>>j&1)v[j]=tiny;
        y[k]=series(calc(a,sec,v,b));
        if(mode&2){
            auto soft=series(calc(a,sec,v,b,true));
            for(int i=0;i<4;i++)y[k][i]-=soft[i];
        }
    }
    for(int j=0;j<m;j++){
        const T d=L[j];const V h={1,d,d*d/2,d*d*d/6};
        for(int k=0;k<(1<<m);k+=2<<j){
            const V &a0=y[k],&b0=y[k+(1<<j)];
            V w{};
            for(int i=0;i<4;i++){
                w[i]=b0[i]/rate[j];
                for(int s=0;s<i;s++)w[i]+=dx[j]*(a0[s]-b0[s])*h[i-1-s];
            }
            y[k]=w;
        }
    }
    V out{};
    for(int k=0;k<=m;k++)out[3-m+k]=common*y[0][k];
    return out;
}
#include "v20puregg_boost.hpp"
inline V hard(const double *u,const Angular &a,int sec,T tiny,T power){
    const T begin=(1-target)/5,span=1-begin;
    const T U=begin+span*u[2],Q=begin+span*u[3];
    T c=1-low(U*Q);
    if(!c)return {};
    V y[4]={};
    T x[4]={powl(u[0],power),powl(u[1],power),U,Q},dx[2]={power/u[0],power/u[1]};
    for(int k=0;k<4;k++){
        if(k==3&&sec==6)continue;
        T v[4]={(k&1)?tiny:x[0],(k&2)?tiny:x[1],U,Q};
        y[k]=series(calc(a,sec,v,0));
    }
    return reduce(y,2,x,dx,1,c*span*span/(U*Q));
}
}
extern "C" void angle(double z){gg::target=z;}
extern "C" void sample(int n,const double *u,double *dst,double tiny,double power,int mode){
    for(int i=0;i<n;i++,u+=7,dst+=24){
        gg::Angular a(u+4);
        for(int sec=0;sec<6;sec++){
            gg::V y{};
            if(mode&8){
                if(sec<2)y=gg::boosted(u,a,sec,tiny,power);
                else if(sec<4)y=gg::hard(u,a,sec+4,tiny,power);
            }else y=gg::one(u,a,sec,tiny,power,mode);
            for(int k=0;k<4;k++)dst[4*sec+k]=double(y[k]);
        }
    }
}
extern "C" void lead(int n,const double *u,double *out,double tiny){
    for(int i=0;i<n;i++,u+=3,out+=2){
        double w[3]={.19,.32,u[2]};
        gg::Angular a(w);
        using T=gg::T;
        T z=gg::target,b=u[0]*z,V=u[1];
        T t[4]={tiny,tiny,V,0};
        out[0]=double((gg::calc(a,1,t,b).f-gg::calc(a,1,t,b,true).f)/(2*u[0]*V));
        T U=1-z+z*u[0],l=(1-z)/U;
        T v[4]={tiny,tiny,U,l+u[1]*(1-l)};
        out[1]=double(gg::calc(a,5,v,0).f*z*(1-l)/(U*v[3]));
    }
}
extern "C" void local(int n,const double *u,double *out){
    for(int i=0;i<n;i++,u+=7,out+=4){
        gg::Angular a(u+4);
        gg::Boost b(a,u[3]);
        auto x=b.eval(u[0],u[1],u[2],false);
        gg::T t[4]={u[0],u[1],u[2],0};
        auto y=gg::calc(a,1,t,u[3]);
        out[0]=double(x.f);out[1]=double(x.l);
        out[2]=double(y.f);out[3]=double(y.l);
    }
}
extern "C" void face(int n,const double *u,double *out){
    for(int i=0;i<n;i++,u+=7,out+=4){
        gg::Angular a(u+4);
        gg::T t[4]={u[0],u[1],1e-48L,0};
        auto x=gg::calc(a,1,t,u[3]);
        auto y=gg::calc(a,1,t,u[3],true);
        out[0]=double(x.f);out[1]=double(y.f);
        out[2]=double(x.l);out[3]=double(y.l);
    }
}
