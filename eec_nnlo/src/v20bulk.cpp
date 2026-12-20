// Four-dimensional double subtraction in the original, untransported charts.
// Private scratch arrays are reused. Call from one thread per shared library.
#include <array>
#include <algorithm>
#include <cmath>
#include <quadmath.h>
#include "v20angpair.hpp"
namespace rr {
#include "bulk5.h"
}
#undef API
namespace rrq {
#include "bulkq.h"
}
#undef API
#include "v20bulkfast.hpp"
namespace tc {
#include "v20angtri.cpp"
}
using namespace std;
using R=long double;
using V=array<R,5>;
using E=array<R,5>;
using Parts=array<V,4>;
static int moment=0,nmom=1;
static V images[16][4];
// In detector mode only one retained subset contributes at its particular root.
static int chosen=0;
static R measured=0;
inline R sq(R x){return x*x;}
inline void plusv(V&v,const V&w,R a=1){for(int k=0;k<5;k++)v[k]+=a*w[k];}
// The three retained clusters have energies p,q,r (mutual d's are one).
V hard(R p,R q,R r,int mask){
    if(chosen&&mask!=chosen)return {};
    R a=p*q,b=p*r,c=q*r,H=a+b+c;
    array<array<R,3>,3> s{{{0,a,b},{a,0,c},{b,c,0}}};
    R w=sq(p*q*r)*(chosen?measured:fast0::measure(s,7,H,moment))/(H*H*H);
    auto tr=[&](R x,R y,R z){return w*(2*x*H+y*y+z*z)/(y*z);};
    return {tr(c,a,b),tr(b,a,c),tr(a,b,c),0,0};
}
// A flag. Each of the two independent pairs either merges or loses one daughter.
V flagA(const E&e){
    struct Cut{R p,q,g,f;int mask;};
    auto emissions=[](R x,R y){
        R X=x*y/sq(x+y),a=-exp(-rr::cut*x/y),b=-exp(-rr::cut*y/x);
        return array<Cut,3>{Cut{x+y,1-1.5L*X,sq(1-X),X*(1-2*X),9},Cut{y,a,a,0,8},Cut{x,b,b,0,1}};
    };
    R h=max(sq(e[0]),sq(e[3]))*max(sq(e[1]),sq(e[4])),l=0;
    for(int i:{0,3})for(int j:{1,4})l+=rr::gate(h/sq(e[i]*e[j]));
    R w=4*rr::gate(h/sq(e[0]*e[1]))/l;
    V y{};
    for(auto a:emissions(e[0],e[3]))for(auto b:emissions(e[1],e[4])){
        V t=hard(a.p,b.p,e[2],a.mask|(b.mask<<1)|4);
        y[0]+=w*t[2]*a.q*b.q;
        y[1]+=w*(t[0]*a.g*b.q+t[1]*a.q*b.g);
        y[3]+=w*(t[0]*a.f*b.q+t[1]*a.q*b.f);
    }
    return y;
}
// Exact nested flag. The short edge is (p,2) in the labels (0,3,4).
V nested(int j,const E&e){
    R r=e[3]/e[0],s=e[4]/e[0],P=1+r+s;
    R b[3]={1,r,s},m=max({1.L,r*r,s*s});
    R w=(j==1?6:3)*rr::gate(m)/(rr::gate(m)+rr::gate(m/(r*r))+rr::gate(m/(s*s)));
    V y{};
    if(!w)return y;
    auto put=[&](R a,const array<R,6>&x,int mask){
        V t=hard(a*e[0],e[1],e[2],mask);
        y[0]+=(t[1]+t[2])*x[0];
        y[1]+=(t[1]+t[2])*x[1];
        y[3]+=(t[1]+t[2])*x[2]+t[0]*x[4];
        y[2]+=t[0]*x[3];y[4]+=t[0]*x[5];
    };
    int p=j-1;
    // The regularized R polynomial has degree <= 2 in mu on this face.
    tc::Num poly(p,r,s,0);
    R B=(1+r)*(1+s)*(r+s),C=sq(r+(p?s:r*s))*P*P*P;
    R den[6]={-8*B*C,8*sq(B)*C,-8*sq(B)*C,-8*sq(B)*C*P,8*C*P,8*sq(B)*C*P};
    array<R,6> x{};
    for(int i=0;i<6;i++)x[i]=w*(poly.a[i][0][0]+poly.a[i][0][2]/2)/den[i];
    put(P,x,31);
    auto close=[&](int i,int k){return (i==p&&k==2)||(i==2&&k==p);};
    for(int h=0;h<3;h++){
        int bit=1<<(h?h+2:0);
        // S, leg h removed, both parent assignments.
        for(int a:{(h+1)%3,(h+2)%3}){
            int d=3-h-a;
            R A=b[a]+b[d],q=b[d]/A,X=b[a]*b[d]/sq(A);
            R f=close(d,h)?0:exp(-rr::cut*b[h]/b[a]);
            R g=close(a,h)?0:exp(-rr::cut*b[h]/b[d]);
            R k=close(a,d)?0:f+g;
            R l=-w*X/6,Q=2/q-2+q,G=1/X-2+X,F=1-2*X;
            put(A,{l*2*f*Q,l*(-f+g+k)*Q,0,l*(f+g+k)*G,l*2*k*F,l*(f+g-k)*F},31-bit);
        }
        // O-D, only h retained.
        int a=(h+1)%3,d=(h+2)%3;
        R t=b[a],q=b[d],f=exp(-rr::cut*t/b[h]),g=exp(-rr::cut*q/b[h]);
        R M=f*g,N,G=0;
        if(close(a,d)){
            R X=t*q/sq(t+q);
            M=0;
            N=2*(f*exp(-rr::cut*q/t)+g*exp(-rr::cut*t/q)-f*g*sq(1-X));
            G=-4*f*g*X*(1-2*X);
        }else N=close(h,a)?f*(exp(-rr::cut*q/t)-g):g*(exp(-rr::cut*t/q)-f);
        put(b[h],{w*4*M/6,w*2*N/6,w*G/6,w*(4*M+2*N)/6,0,w*G/6},6|bit);
    }
    return y;
}
// B or C, t=0. Contract the spin-averaged universal residue with each hard system.
V triple(int j,const E&e,R v,R mu,tc::Num&poly){
    R r=e[3]/e[0],s=e[4]/e[0],P=e[0]+e[3]+e[4];
    V y{};
    for(int k=0;k<7;k++){
        int i=(k-1)%3,sel=k==0?1:8*(i+1)+(k<=3?2:4);
        R a=e[i==0?0:i+2];
        int bit=1<<(i==0?0:i+2);
        V h=hard(k==0?P:k<=3?P-a:a,e[1],e[2],k==0?31:k<=3?31-bit:6|bit);
        tc::V q{};
        tc::value(j-1,r,s,v,mu,poly,q,sel);
        y[0]+=(h[1]+h[2])*q[0];
        y[1]+=(h[1]+h[2])*q[2];
        y[3]+=(h[1]+h[2])*q[4]+h[0]*q[8];
        y[2]+=h[0]*q[6];
        y[4]+=h[0]*q[10];
    }
    return y;
}
V pairface(int p,const E&e,R a,R c){
    auto x=v20ap::core(p,e,a,c,[&](const v20ap::Args&arg){
        if(chosen){
            int mask=31;
            if(arg.selector&1)mask-=16;
            if(arg.selector&2)mask-=1<<p;
            if(arg.l>=0&&arg.l!=p)mask-=1<<arg.l;
            return chosen==mask?measured:0.L;
        }
        return fast0::measure(arg.S,arg.l<0?15:15-(1<<arg.l),arg.H,moment);
    });
    return {x[0],x[2],x[4],x[6],x[8]};
}
// e[3], e[4] store unit fractions. Map them to the exact support caps,
// including the change of both reference legs. The log Jacobian is one.
E physical(const E&e,int j,R t,R u,R c,R d,R cd){
    R x=t,y=j?t*u:u,a=1+x-2*sqrt(x)*c,b,h,w;
    R m=2*sqrt(x*y)*cd,l=2*sqrt(y)*d;
    if(j==0){b=1+y+l;h=y;w=a+y+l-m;}
    else if(j==1){b=y;h=1+y-l;w=x+y-m;}
    else {b=x+y+m;h=a+y+m-l;w=y;}
    auto cap=[&](R x,R y){return min({e[0]/sqrt(y),e[1]/sqrt(x),e[2]/sqrt(x*y)});};
    E v=e;
    v[3]=sqrt(2.L)*cap(x,a)*e[3];
    R C=cap(b,h);
    if(w>0)C=min(C,min({e[1]*e[2]/sqrt(x*b*w),e[0]*e[2]/sqrt(a*h*w),e[0]*e[1]/sqrt(w)})/v[3]);
    v[4]=sqrt(2.L)*C*e[4];
    return v;
}
V real5(int j,const E&e,R t,R u,R c,R d,R cd,int ext,int slot){
    if(moment)return images[slot][moment];
    rr::M M{};
    R w=rr::chart(j,e.data(),t,u,c,d,cd,M);
    for(auto&v:images[slot])v={};
    if(w>0){
        rr::Row val[4]{};
        fast0::forest(M,val,nmom,ext);
        R f=w*t*u*(j?t:1)*sq(e[0]*e[1]*e[2]*e[3]*e[4]);
        for(int b=0;b<nmom;b++)for(int k=0;k<5;k++)images[slot][b][k]=f*val[b][3*k];
    }
    return images[slot][0];
}
// Ordered entries are F(t,u), F(t,0), F(0,u), F(0,0). Both angles
// have a quarter-turn image for their traceless spin correlation.
Parts point(int j,const E&e,R t,R u,R theta,R phi,int rot,int move,int ext){
    int n=rot;
    auto energy=[&](R x,R y,R c,R d,R cd){
        return move?physical(e,j,x,y,c,d,cd):e;
    };
    Parts out{};
    E e0=energy(0,0,0,0,0);
    if(j==0)out[3]=flagA(e0);
    else out[3]=nested(j,e0);
    if(j){
        R v=sqrt(u);
        tc::Num poly(j-1,e0[3]/e0[0],e0[4]/e0[0],v);
        for(int k=0;k<n;k++)plusv(out[2],triple(j,e0,v,cos(phi+k*rr::pi/2),poly),1.L/n);
    }
    for(int k=0;k<n;k++){
        R z=theta+k*rr::pi/2,c=cos(z);
        auto p=energy(t,0,c,j==2?c:0,j==2?1:0);
        plusv(out[1],pairface(j==0?1:j==1?0:3,p,t,c),1.L/n);
        if(j==0){
            R d=cos(phi+k*rr::pi/2);
            E q=energy(0,u,0,d,0);
            swap(q[0],q[1]);swap(q[3],q[4]);
            plusv(out[2],pairface(1,q,u,-d),1.L/n);
        }
        for(int l=0;l<n;l++){
            R a=phi+l*rr::pi/2;
            R d=cos(j?z+a:a),cd=cos(j?a:z-a);
            E s=energy(t,u,c,d,cd);
            plusv(out[0],real5(j,s,t,u,c,d,cd,ext,k*n+l),1.L/(n*n));
        }
    }
    return out;
}
API void bulk(int count,int j,double*in,double*dst,int rot,int move,int ext,int nb){
    nmom=nb;
    chosen=0;
    for(int a=0;a<count;a++,in+=9){
        E e{};for(int k=0;k<5;k++)e[k]=in[k];
        for(moment=0;moment<nmom;moment++){
        auto parts=point(j,e,in[5],in[6],in[7],in[8],rot,move,ext);
        for(auto&v:parts)for(R x:v)*dst++=double(x);
        for(int k=0;k<5;k++){
            bool t=in[5]<1,u=in[6]<1;
            *dst++=double(parts[0][k]-u*parts[1][k]-t*parts[2][k]+(t&&u)*parts[3][k]);
        }
        }
    }
}
#include "v20bulkroot.hpp"
