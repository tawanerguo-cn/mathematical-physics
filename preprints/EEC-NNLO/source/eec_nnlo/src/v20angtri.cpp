#include <cmath>
#include <array>
#include <algorithm>
using namespace std;
using R=long double;
#include "trijet.h"
#ifdef _WIN32
#define API extern "C" __declspec(dllexport)
#else
#define API extern "C"
#endif
constexpr R cut=0.56145948356688516982414321L;
R gate(R x){return x>=2?0:x<=1?1:(2-x)*(2-x)*(2*x-1);}
R sq(R x){return x*x;}
using V=array<R,12>;
struct Num{
    R a[6][2][24]={};
    Num(int kind,R r,R s,R v){
        R pr[24],ps[24],pv[24];pr[0]=ps[0]=pv[0]=1;
        for(int i=1;i<24;i++)pr[i]=r*pr[i-1],ps[i]=s*ps[i-1],pv[i]=v*pv[i-1];
        for(auto&q:num)if(q.n==kind)a[q.i][q.h][q.c]+=q.d*pr[q.r]*ps[q.s]*pv[q.v];
    }
    R at(int i,int h,R c){
        R v=0;
        for(int j=23;j>=0;j--)v=v*c+a[i][h][j];
        return v;
    }
};
void add(V&out,int i,R scale,R base,R der,R ln){
    out[2*i]+=scale*base;
    out[2*i+1]+=scale*(der+ln*base);
}
void value(int kind,R r,R s,R v,R c,Num&num,V&out,int sel){
    R u=v*v,P=1+r+s;
    R e[3]={1,r,s},x=kind?1+u+2*v*c:u,y=kind?u:1+u-2*v*c;
    R z=gate(8*y/min(1.L,x));
    R h=max({1.L,r*r,s*s});
    R rho=gate(h)/(gate(h)+gate(h/(r*r))+gate(h/(s*s)));
    R W=(kind?3*z:6*(1-z)*gate(u)/(gate(u)+gate(1/u)))*rho;
    if(!W)return;
    R d[3][3]={{0,1,x},{1,0,y},{x,y,0}};
    R L=2*logl(r*s),A=(kind?x:y),B=(1+r)*(1+s)*(r+s),C=sq(r+s*x+r*s*y)*P*P*P;
    R den[6]={-8*A*B*C,8*sq(A*B)*C,-8*sq(A*B)*C,-8*sq(A*B)*C*P,8*A*C*P,8*sq(A*B)*C*P};
    if(sel&1)for(int i=0;i<6;i++)add(out,i,W/den[i],num.at(i,0,c),num.at(i,1,c),L-6*logl(P));
    if(sel&2)for(int l=0;l<3;l++)if(sel<8||l==(sel>>3)-1)for(int rev=0;rev<2;rev++){
        int a=(l+1+rev)%3,b=(l+2-rev)%3;
        R p=e[a]+e[b],t=e[a]/p,q=e[b]/p,X=t*q;
        R U=d[a][b],V=d[a][l],T=d[b][l];
        R f=exp(-cut*e[l]/e[a])/V,g=exp(-cut*e[l]/e[b])/T;
        R k=U/(T*V)*exp(-cut*e[l]*(V/e[b]+T/e[a])/U);
        R pref=-W*u*X/(6*U),ln=L-6*logl(p);
        R pq=2/q-2+q,pg=1/X-2+X,pf=1-2*X;
        add(out,0,pref*2*f,pq,q,ln);
        add(out,1,pref*(-f+g+k),pq,q,ln);
        add(out,3,pref*(f+g+k),pg,0,ln);
        add(out,4,pref*2*k,pf,2*X,ln);
        add(out,5,pref*(f+g-k),pf,2*X,ln);
    }
    if(sel&4)for(int h=0;h<3;h++)if(sel<8||h==(sel>>3)-1){
        int a=(h+1)%3,b=(h+2)%3;
        R t=e[a],q=e[b],p=e[h],U=d[h][a],V=d[h][b],T=d[a][b];
        R f=exp(-cut*t/p),g=exp(-cut*q/p);
        R J=(1/(U*T)+1/(V*T)-1/(U*V)),X=t*U/(t*U+q*V),Y=t/(t+q);
        R K=t*q/(T*(t*U+q*V)*(t+q)),Z=sq(t*q*(U-V)/(T*(t*U+q*V)*(t+q)));
        R L0=(1-(X+Y-2*X*Y)/2)*J+Z-2*K;
        auto corr=[&](R U,R V,R t,R q,R f,R g){
            return f/U*(U/(V*T)*exp(-cut*q*(V/t+T/p)/U)+exp(-cut*q/t)/T-g/V);
        };
        R Cor=corr(U,V,t,q,f,g)+corr(V,U,q,t,g,f);
        R M=f*g/(U*V),N=Cor-f*g*L0,Q=-f*g*Z,G=-4*f*g*(K-Z);
        R pref=W*u/6,ln=L-6*logl(p);
        add(out,0,pref,4*M,0,ln);
        add(out,1,pref,2*N,2*Q,ln);
        add(out,2,pref,G,0,ln);
        add(out,3,pref,4*M+2*N,2*Q,ln);
        add(out,5,pref,G,0,ln);
    }
}
API void evaluate(int kind,double r,double s,double v,int n,const double*cs,double*out,int select){
    Num P(kind,r,s,v);
    for(int j=0;j<n;j++){
        V q{};value(kind,r,s,v,cs[j],P,q,select);
        for(int i=0;i<12;i++)*out++=q[i];
    }
}
