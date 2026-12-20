#pragma once
#include <array>
#include <algorithm>
#include <cmath>
namespace v20ap {
using T=long double;
using Vec=std::array<T,10>;
using En=std::array<T,5>;
using Inv=std::array<std::array<T,4>,4>;
using C2=std::array<T,2>;
inline T sq(T x){return x*x;}
constexpr T cut=.56145948356688516982414321L;
#include "v4b_poly.hpp"
#include "v20angpair_k.hpp"
struct J{T v,d; J(T v0=0,T d0=0):v(v0),d(d0){}};
inline J operator+(J a,J b){return J(a.v+b.v,a.d+b.d);}
inline J operator-(J a,J b){return J(a.v-b.v,a.d-b.d);}
inline J operator*(J a,J b){return J(a.v*b.v,a.d*b.v+a.v*b.d);}
inline T gate(T x){return x>=2?0:x<=1?1:(2-x)*(2-x)*(2*x-1);}
struct Args{
    int p,selector,l; // p=P, selector 0=sum,1=original p,2=original 4,3=both omitted. l=omitted spectator or -1.
    T H,wt,ln;
    Inv S;
};
inline void put(Vec&o,int i,J a,T w,T l){
    o[2*i]+=a.v*w;o[2*i+1]+=(a.d+l*a.v)*w;
}
inline void beam(const Inv&S,T H,int p,J q,J g,J f,T wt,T ln,Vec&out){
    static constexpr int perm[6][4]={{0,1,2,3},{2,3,0,1},{0,2,1,3},{1,3,0,2},{0,3,1,2},{1,2,0,3}};
    J Gq{},Aq{},Gg{},Ag{},D{},E{};
    for(auto&u:perm){
        int i=u[0],j=u[1],k=u[2],l=u[3];
        T a=S[i][j]/H,b=S[i][k]/H,c=S[i][l]/H,d=S[j][k]/H,e=S[j][l]/H,h=S[k][l]/H;
        T X[4]={},Y[4]={},Z[4]={},I[4]={},z=b*e-c*d;
        gg(a,b,c,d,e,h,z,X,Y);
        tree3(a,b,c,d,e,h,z,Z);
        tree4(a,b,c,d,e,h,0,I);
        tree4(a,d,e,b,c,h,0,I);
        tree4(a,c,b,e,d,h,0,I);
        tree4(a,e,d,c,b,h,0,I);
        auto J0=[](const T*a){return J(a[0],-a[1]);};
        if(p==i||p==j)Gq=Gq+J0(X),Aq=Aq+J0(Y);
        else Gg=Gg+J0(X),Ag=Ag+J0(Y);
        D=D+J0(Z);E=E+J0(I);
    }
    T w=wt*4/(6*H);
    put(out,0,q*(Gq+E),w,ln);
    put(out,1,q*(Aq-.5L*E)+g*Gg,w,ln);
    put(out,2,g*Ag,w,ln);
    put(out,3,q*D+f*Gg,w,ln);
    put(out,4,f*Ag,w,ln);
}
inline J operator/(J a,T t){return J(a.v/t,a.d/t);}
inline J operator-(J a){return J(-a.v,-a.d);}
inline T dip(const Inv&S,int i,int j,int l,T y=1){return S[i][j]/(S[i][l]*S[j][l])*std::exp(-cut*(S[i][l]+S[j][l]/y)/S[i][j]);}
inline void vecadd(Vec&o,J u,J g,J f,C2 c,T w,T l){
    put(o,0,u*c[0],w,l);put(o,1,u*c[1]+g*c[0],w,l);put(o,2,g*c[1],w,l);
    put(o,3,f*c[0],w,l);put(o,4,f*c[1],w,l);
}
inline J quark(T y){return J(2/(1-y)-2+(1-y),1-y);}
template<class M> Vec core(int p,const En&e,T t,T c,const M&measure){
    T h=1+t-2*std::sqrt(t)*c;
    T m=std::min({1.L,t,h});
    T A=gate(t/m),B=gate(h/m),C=gate(1/m);
    Vec out{};if(!A)return out;
    Inv D={{{0,1,1,t},{1,0,1,h},{1,1,0,1},{t,h,1,0}}};
    T r[10],mx=0;int id=0;
    for(int i=0;i<5;i++)for(int j=0;j<i;j++)for(int k=0;k<j;k++){
        int l=i==4?p:i;
        T u=sq(e[i]*e[j]*e[k])*D[l][j]*D[j][k]*D[l][k];
        r[id++]=u;mx=std::max(u,mx);
    }
    if(mx>=2*r[0])return out;
    T rho=0;
    for(auto v:r)if(v>0)rho+=gate(mx/v);
    rho=gate(mx/r[0])/rho;
    T energy=sq(e[0]*e[1]*e[2]*e[3]*e[4]);
    T pref=(p==3?3:6)*rho*A/(A+B+C)*t*energy/(e[p]*e[4]);
    T expo=std::log(energy*4*(1-c*c))-1;
    T P=e[p]+e[4],x=e[p]/P,y=e[4]/P,X=x*y,ex=std::exp(-cut*y/x)*x/y,ey=std::exp(-cut*x/y)*y/x;
    J pq=.5L*(quark(x)+quark(y)),pg=1/X-2+X,pf(1-2*X,2*X);
    for(int sel=0;sel<4;sel++){
        En E=e;E[p]=sel==0?P:sel==1?e[p]:sel==2?e[4]:0;
        Inv S{};for(int i=0;i<4;i++)for(int j=0;j<i;j++)S[i][j]=S[j][i]=D[i][j]*E[i]*E[j];
        for(int l=-1;l<4;l++){
            if((sel==3)!=(l==p))continue;
            T H=0;
            for(int i=0;i<4;i++)if(i!=l)for(int j=0;j<i;j++)if(j!=l)H+=S[i][j];
            T obs=measure(Args{p,sel,l,H,0,0,S});
            if(!obs)continue;
            T wt=pref*obs/(H*H*H),ln=expo-5*std::log(H);
            T ex0=sel==1?ex:ey;
            if(l==-1){
                beam(S,H,p,sel?J(-ex0):pq,sel?J(-ex0):pg,sel?J():pf,wt,ln,out);
                continue;
            }
            int I[3],n=0;for(int i=0;i<4;i++)if(i!=l)I[n++]=i;
            for(int i=0;i<3;i++){
                int g=I[i],a=I[(i+1)%3],b=I[(i+2)%3];
                T z=S[a][g],w=S[b][g];
                T t0=(2*S[a][b]*H+z*z+w*w)/(z*w);
                J tree(t0/3,(t0+sq(z+w)/(z*w))/3);
                for(int k=0;k<3;k++){
                    int i0=I[(k+1)%3],j0=I[(k+2)%3];
                    C2 co=(k==i?C2{2,-1}:C2{0,1});
                    if(sel==3){
                        Inv L=S;
                        for(int d=0;d<4;d++)L[p][d]=L[d][p]=D[p][d]*E[d]*P;
                        T G=dip(L,i0,j0,p);
                        vecadd(out,0,-tree*pg*G,-tree*pf*G,co,wt,ln);
                        for(int m=0;m<2;m++){
                            for(int d=0;d<4;d++)L[p][d]=L[d][p]=D[p][d]*E[d]*(m?e[4]:e[p]);
                            vecadd(out,0,tree*(m?ey:ex)*dip(L,i0,j0,p),0,co,wt,ln);
                        }
                        continue;
                    }
                    if(j0==p)std::swap(i0,j0);
                    T W=dip(S,i0,j0,l);
                    auto change=[&](T f){return i0==p?dip(S,i0,j0,l,f)-W:0;};
                    if(sel){
                        T delta=change(sel==1?y/x:x/y);
                        vecadd(out,tree*(g==p?0:W),tree*((g==p?W:0)+delta/2),0,co,wt*ex0,ln);
                    }else{
                        T dx=change(x),dy=change(y);
                        if(g==p)vecadd(out,0,tree*pg,tree*pf,co,-wt*(W+(dx+dy)/2),ln);
                        else vecadd(out,tree*(quark(x)*(W+dx)+quark(y)*(W+dy))/2,tree*(quark(x)-quark(y))*(dy-dx)/4,0,co,-wt,ln);
                    }
                }
            }
        }
    }
    return out;
}
inline T Cweight(const Args& a){
    T X[4]={},w=0;
    for(int i=0;i<4;i++)for(int j=0;j<4;j++)if(j!=a.l)X[i]+=a.S[i][j];
    for(int i=0;i<4;i++)if(i!=a.l)for(int j=0;j<i;j++)if(j!=a.l){
        T s=a.S[i][j];w+=3*s*(1-s*a.H/(X[i]*X[j]))/a.H;
    }
    return w;
}
}
inline v20ap::Vec ap4(int p,const v20ap::En&e,v20ap::T t,v20ap::T c,v20ap::T z=-1){
    if(z>=0)throw "Use v20ap::core with the desired angular observable";
    return v20ap::core(p,e,t,c,v20ap::Cweight);
}
