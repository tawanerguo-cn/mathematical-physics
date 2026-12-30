#include "v20mixspin.hpp"
#include <array>
#include <algorithm>
#include <cmath>
namespace mixgg {
#ifdef MIXGG_LONG
using T=long double;
#else
using T=double;
#endif
using V=std::array<T,4>;
using C=purespin::detail::C<T>;
inline T sq(T x){return x*x;}
constexpr T pi=3.141592653589793238462643383279502884L;
inline C cis(T x){return {std::cos(x),std::sin(x)};}
inline T norm(T z){return 1/(z*z*(1-z));}
inline T smooth(T q){return sq(std::sin(pi*q/2));}
inline T jac(T q){return pi*std::sin(pi*q)/2;}
struct Node {
    T f=0,log=0;
    inline V series()const{
        const T q=f*log,r=q*log/2;
        return {f,q,r,r*log/3};
    }
};
struct Disk {
    C phase,dir;
    T R2,scale,t;
    Disk(const C& psi,T rad):t(rad){
        // w=((1+chi)/(1-chi))^2. 1-w=rad*dir.
        const C p=psi*rad,plus=C(1)+p,minus=C(1)-p;
        const T g=minus.sq(),h=plus.sq();
        const C y=(plus*minus.cc())*(1/std::sqrt(h*g));
        phase=y*y;R2=sq(h/g);scale=16/(h*g);
        dir=(psi*minus.cc()*minus.cc())*(-4/(g*g));
    }
};
struct Shape {
    T z,p,pc,dp,tiny;
    C psi,phi;
    bool rotate=false;
    Disk disk,edge;
    Shape(const double* v,T zz,T small,T rad):
        z(zz),p(smooth(v[4])),pc(smooth(1-v[4])),dp(jac(v[4])),tiny(small),
        psi(cis(2*pi*v[5])),phi(cis(2*pi*v[6])),disk(psi,rad),edge(psi,0){}
    // g0=photon, g1=i, g2=j. p2=(squared direction down) is kept
    // separately to avoid rounding a fraction to unity.
    inline Node gamma(int sec,T m,T b,T width,bool co)const{
        const Disk& d=co?edge:disk;
        const T ga=m*((sec&1)?b:1)/2,qq=m*((sec&1)?1:b)/2;
        const T gi=sec>=2?1-qq:qq,giv=sec>=2?qq:1-qq;
        const T s=gi*d.R2;
        const T U=width*std::min(T(1),s/giv),V0=width*std::min(T(1),giv/s);
        const T A=1-U,B=1-V0,E=1-U*V0;
        const C ph=rotate?d.phase*phi:phi;
        const T c0=1-2*std::sqrt(U*V0*ga*(1-ga))*ph.r;
        const T c1=1-2*std::sqrt(U*V0*gi*giv)*d.phase.r;
        const T W=(d.phase*std::sqrt(ga*giv)-ph*std::sqrt(gi*(1-ga))).sq();
        const T Z=W*E/(c0*c1);
        if(Z>=z||W<=0)return {};
        const T l=std::log1p((z-Z)/(1-z));
        const T m0=c1*std::expm1(p*l)/W,m1=c0*std::expm1(pc*l)/W;
        const T u[3]={m0*ga,m1*gi,U},v[3]={m0*(1-ga),m1*giv,V0};
        const T c[3]={ph.r,d.phase.r,1},sm[3]={ph.i,d.phase.i,0};
        const T H=(z/(1-z))*(1-Z)*c0*c1/W;
        const C delta=d.dir*(std::sqrt(u[1]*v[2])*d.t);
        const T N=co?mixspin::tree_limit(A,B,u,v,c,sm,d.dir.r,d.dir.i):
           mixspin::tree(A,B,u,v,c,sm,delta.r,delta.i);
        const T weight=4*norm(z)*l*dp*N/(H*H*H*A*B*(1-ga)*(1-qq));
        const T k=u[0]*v[0]/H*(u[1]*v[1]/H)*(U/width)*(V0/width)/H*d.scale/((sec&1)?b:b*b);
        return {weight,std::log(k)};
    }

    inline Node colored(T m,T U,T V0)const{
        const Disk& d=disk;
        const T gj=m/2,gjv=1-gj,n=gj+d.R2*gjv;
        const T gi=gj/n,giv=d.R2*gjv/n;
        const C fi=phi*d.phase;
        const T A=1-U,B=1-V0,E=1-U*V0;
        const T c1=1-2*std::sqrt(U*V0*gi*giv)*fi.r;
        const T c2=1-2*std::sqrt(U*V0*gj*gjv)*phi.r;
        const T W=gi*gjv*d.dir.sq()*d.t*d.t;
        const T Z=W*E/(c1*c2);
        if(Z>=z||W<=0)return {};
        const T l=std::log1p((z-Z)/(1-z));
        const T m1=c2*std::expm1(p*l)/W,m2=c1*std::expm1(pc*l)/W;
        const T u[3]={U,m1*gi,m2*gj},v[3]={V0,m1*giv,m2*gjv};
        const T c[3]={1,fi.r,phi.r},sm[3]={0,fi.i,phi.i};
        const T H=(z/(1-z))*(1-Z)*c1*c2/W;
        const C delta=phi*d.dir*(std::sqrt(u[1]*v[2])*d.t);
        const T N=mixspin::tree(A,B,u,v,c,sm,delta.r,delta.i);
        const T weight=2*norm(z)*l*dp*N/(H*H*H*A*B*gjv);
        const T k=u[1]*v[1]/H*(u[2]*v[2]/H)/H*d.scale*d.t*d.t;
        return {weight,std::log(k)};
    }
    // Both colored legs are measured. The 1/W from their pair pole cancels
    // against the inverse mass H. Use independent polar angles in this chart.
    inline Node independent(T gi,T giv,T gj,T gjv,T U,T V0,T A=1,T B=1)const{
        const T E=A+B*U;
        const T c1=1-2*std::sqrt(U*V0*gi*giv)*psi.r;
        const T c2=1-2*std::sqrt(U*V0*gj*gjv)*phi.r;
        const C st=phi*std::sqrt(gi*gjv)-psi*std::sqrt(gj*giv);
        const T W=st.sq(),Z=W*E/(c1*c2);
        if(Z>=z||W<=0)return {};
        const T l=std::log1p((z-Z)/(1-z));
        const T m1=c2*std::expm1(p*l)/W,m2=c1*std::expm1(pc*l)/W;
        const T u[3]={U,m1*gi,m2*gj},v[3]={V0,m1*giv,m2*gjv};
        const T c[3]={1,psi.r,phi.r},sm[3]={0,psi.i,phi.i};
        const T H=(z/(1-z))*(1-Z)*c1*c2/W;
        const C delta=st*std::sqrt(m1*m2);
        const T N=mixspin::tree(A,B,u,v,c,sm,delta.r,delta.i);
        const T weight=(pi*pi/2)*norm(z)*l*dp*N/(H*H*H*A*B*W);
        const T k=sq(m1*m2)*std::sqrt(gi*giv*gj*gjv)*W/(H*H*H);
        return {weight,std::log(k)};
    }
    inline V leg(int sec,T m,const T *x,const T *dx)const{
        const T rates[3]={(sec&1)?T(1):T(2),2,2};
        V y[8];
        for(int k=0;k<8;k++){
            y[k]=gamma(sec,m,(k&1)?tiny:x[0],(k&2)?tiny:x[1],k&4).series();
        }
        for(int j=0;j<3;j++){
            const T d=rates[j]*std::log(x[j]);
            const V h={1,d,d*d/2,d*d*d/6};
            for(int k=0;k<8;k+=2<<j){
                const V &a=y[k],&b=y[k+(1<<j)];
                V w{};
                for(int i=0;i<4;i++){
                    w[i]=b[i]/rates[j];
                    for(int s=0;s<i;s++)w[i]+=dx[j]*(a[s]-b[s])*h[i-1-s];
                }
                y[k]=w;
            }
        }
        return y[0];
    }
};
inline T splitting(T x){return 1-x+x*x/2;}
inline void sample(const double* u,double* out,T z,T tiny,T power,int mode){
    const T v=(mode&128)?std::sqrt(T(u[3])):u[3];
    const T m=smooth(v),mj=jac(v)/m/((mode&128)?2*v:1);
    T x[3],dx[3];
    for(int j=0;j<3;j++){
        x[j]=std::pow(T(u[j]),power);dx[j]=power/u[j];
    }
    if(mode&4){
        for(int j=1;j<3;j++){x[j]=smooth(u[j]);dx[j]=jac(u[j])/x[j];}
    }
    if(mode&128){
        x[1]=sq(T(u[1]))*u[1];dx[1]=3/u[1];
    }
    if(mode&512){
        // When |1-chi|^4 is comparable with beta, the ratio U/V crosses
        // unity in the small-beta chart. Sample beta with a fourth power.
        x[0]=sq(sq(T(u[0])));dx[0]=4/u[0];
    }
    Shape a(u,z,tiny,x[2]);
    const C ps0=a.psi;
    if(mode&2048){
        // Only the subtracted t integral uses this Jacobian. At t=0
        // the distribution is A+B cos(2 psi)+C sin(2 psi), so the
        // equally populated quadrants integrate this face unchanged.
        const T v=4*u[5],i=std::floor(v),q=v-i;
        x[2]=smooth(u[2]);dx[2]=jac(u[2])*jac(q)/x[2];
        a.psi=cis((i+smooth(q))*pi/2);
        a.disk=Disk(a.psi,x[2]);a.edge=Disk(a.psi,0);
    }
    if(mode&16)a.rotate=true;
    const C old=a.phi;
    if(mode&32)a.phi=cis(pi*u[6]/2);
    else if(mode&64)a.phi=cis(pi*u[6]);
    if(mode&1)for(int i=0;i<4;i++){
        // In opposite hemispheres m->0 can retain support if |w|^2=O(m).
        // This has disk area O(sqrt(m)). A fourth power at this endpoint
        // leaves a finite second moment for the remaining dlog m density.
        const bool high=(mode&256)&&i>=2;
        const T p0=high?smooth(u[3]):1;
        T mm=high?sq(p0):m,jm=high?2*jac(u[3])/p0:mj;
        if((mode&1024)&&i>=2&&z>T(.5)){
            // At beta=lambda=t=0 the cut Z=z crosses the opposite
            // hemisphere at m0. Smooth the map on both sides.
            const T m0=2*(1-z),r=T(.25);
            if(u[3]<r){
                const T h=u[3]/r,s0=smooth(h);
                mm=m0*sq(s0);jm=2*jac(h)/(r*s0);
            }else{
                const T h=(u[3]-r)/(1-r);
                mm=m0+(1-m0)*smooth(h);jm=(1-m0)*jac(h)/((1-r)*mm);
            }
        }
        V y=a.leg(i,mm,x,dx);
        if(mode&32){
            a.phi=-a.phi;
            V q=a.leg(i,mm,x,dx);
            a.phi=-a.phi;
            for(int j=0;j<4;j++)y[j]=(y[j]+q[j])/2;
        }
        for(int j=0;j<4;j++)out[4*i+j]=double(y[j]*jm);
    }
    a.phi=old;a.psi=ps0;
    if(mode&2){
        const T U=smooth(u[0]),V0=smooth(u[1]);
        const T gi=smooth(u[2]),giv=smooth(1-u[2]),gj=smooth(u[3]),gjv=smooth(1-u[3]);
        const Node f=(mode&8)?a.independent(gi,giv,gj,gjv,U,V0,smooth(1-u[0]),smooth(1-u[1])):a.colored(m,U,V0);
        const Node s=(mode&8)?a.independent(gi,giv,gj,gjv,0,0):a.colored(m,0,0);
        const T w=(mode&8)?1:dx[2]*mj;
        V h=s.series();
        for(int j=0;j<3;j++)out[16+j]=double(h[j]*w);
        out[19]=double((f.f-splitting(U)*splitting(V0)*s.f)*w*jac(u[0])*jac(u[1])/(U*V0));
    }
}
}
extern "C" void sample(int n,const double *u,double* out,double z,double tiny,double power,int mode){
    for(int i=0;i<n;i++,out+=20,u+=7)mixgg::sample(u,out,z,tiny,power,mode);
}
extern "C" void local(int n,const double *u,double* out,double z,double tiny){
    using namespace mixgg;
    for(int i=0;i<n;i++,u+=7,out+=24){
        Shape a(u,z,tiny,u[2]);
        auto put=[&](int i,Node x){out[2*i]=double(x.f);out[2*i+1]=double(x.log);};
        for(int j=0;j<4;j++){
            put(j,a.gamma(j,u[3],u[0],u[1],false));
            put(4+j,a.gamma(j,u[3],u[0],u[1],true));
        }
        put(8,a.colored(u[3],u[0],u[1]));
        put(9,a.colored(u[3],0,0));
        put(10,a.colored(u[3],0,u[1]));
        put(11,a.colored(u[3],u[0],0));
    }
}
