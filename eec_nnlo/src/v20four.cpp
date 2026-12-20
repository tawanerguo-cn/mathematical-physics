// Legendre-Mellin interpolants for the measured CDR four-parton cut.
// Use a rational energy variable and three charts at the unresolved
// detector-soft corner. See derivations/v20four.md for the weights.
#include <algorithm>
#include <array>
#include <iostream>
#include <iomanip>
#include <cstdlib>
#include <cmath>
#include <string>
#include <vector>
#include "v4b_geom.hpp"
#include "v4b_poly.hpp"
#include "kernels.hpp"

using S=std::array<T,5>;
using Result4=std::array<S,10>;
using Sum=std::array<std::array<long double,5>,10>;
constexpr int ord[6][6]={{0,1,2,3,4,5},{5,1,3,2,4,0},{1,0,2,3,5,4},
                         {4,0,3,2,5,1},{2,0,1,4,5,3},{3,0,4,1,5,2}};
constexpr int mxrate=12;
struct Node4{
    T x,logt,jac;
    // reg[a] integrates t^(ab) dt, pole[a] integrates b t^(ab) dlog t.
    S reg[mxrate+1],pole[mxrate+1];
};
inline S mul(const S&a,const S&b){
    return {a[0]*b[0],a[1]*b[0]+a[0]*b[1],a[2]*b[0]+a[1]*b[1]+a[0]*b[2],
       a[3]*b[0]+a[2]*b[1]+a[1]*b[2]+a[0]*b[3],
       a[4]*b[0]+a[3]*b[1]+a[2]*b[2]+a[1]*b[3]+a[0]*b[4]};
}
std::vector<Node4> grid4(int n,int mapping){
    using Jet=std::array<long double,5>;
    auto nodes=gauss(n);
    std::vector<Node4> v(n+1);
    Jet endpoints{};
    for(int i=0;i<=n;i++){
        long double t=i==n?tiny:nodes[i].x;
        long double u=1-t,ratio=1;
        for(int j=1;j<mapping;j++)ratio=1+ratio*u;
        v[i].x=t*ratio;
        v[i].logt=logl(t);
        v[i].jac=mapping*powl(u,mapping-1);
        if(i==n){
            v[i].jac/=ratio;
            for(int a=1;a<=mxrate;a++){
                v[i].pole[a][0]=1.L/a;
                long double scale=1;
                for(int j=1;j<5;j++){
                    v[i].pole[a][j]=scale*endpoints[j-1];scale*=a;
                }
            }
            break;
        }
        // Exact Mellin transform of the shifted Legendre cardinal.
        Jet val{},M={1,-1,1,-1,1};
        long double p=1,q=0;
        for(int k=0;k<n;k++){
            long double factor=nodes[i].w*(2*k+1)*p;
            for(int j=0;j<5;j++)val[j]+=factor*M[j];
            long double r=((2*k+1)*(2*t-1)*p-k*q)/(k+1);
            q=p;p=r;
            long double prev=0,prevnew=0;
            for(int j=0;j<5;j++){
                long double tmp=(prev-k*M[j]-prevnew)/(k+2);
                prev=M[j];M[j]=prevnew=tmp;
            }
        }
        for(int j=0;j<5;j++)endpoints[j]-=val[j]/t;
        for(int a=0;a<=mxrate;a++){
            long double scale=1;
            for(int j=0;j<5;j++){
                v[i].reg[a][j]=scale*val[j];
                if(j<4)v[i].pole[a][j+1]=scale*val[j]/(t*ratio);
                scale*=a;
            }
        }
    }
    return v;
}

struct Image{
    T g,A,B,u,h,v,k,m,P,Q,L,w,lnarg;
};
Image image4(int sector,T X,T Y,T b,T r){
    T t,R,s,jac,dr;
    if(sector<4){
        t=t0*X;
        T slope=(sector&2)?eta-t0:-t0;
        dr=X*slope*Y*((sector&1)?b:1);
        R=t+dr;
        s=Y*((sector&1)?1:b);
        jac=t0*X*std::abs(slope)*Y;
    }else if(sector==4){
        t=t0*X*Y;R=eta*X;dr=R-t;s=b;jac=t0*eta*X;
    }else{
        t=t0*Y;R=eta+(1-eta)*X;dr=R-t;s=b;jac=t0*(1-eta);
    }
    T m=4*(1-z)/z*sq(t/(1-t*t)),d=std::sqrt(1-z)*(1+t*t)/(1-t*t);
    T H=(1-sq(t/t0))*(1-sq(t*t0))/sq(1-t*t);
    T ymax=H/(1+d),y=ymax*r,D=1-z*y,A=H-y,x=A/D,B=y*d*d/D,g=z*x*y;
    T den=(1+R*R)*(1+t*t),ang=4*R*t*s*s/(1+s*s);
    T u=(sq(dr)+ang)/den,v=(sq(R+t)-ang)/den;
    T h=1-u,k=(sq(1-R*t)+ang)/den;
    T P=-4*A*B*R*t*(1-s*s)/((1+s*s)*den);
    T Q=A*B*(u*v-(dr*(R+3*t-4*t*t*(R+t)/(1+t*t))-ang)/den);
    T L=A*B*(4*sq(t/(1+t*t))-u*k);
    T J=4*sq(x*y)*ymax/(2*D)*2*m*(1+t*t)/(t*(1-t*t))*jac;
    T w=J*2*R/sq(1+R*R)*2/(1+s*s)*X*Y/pi;
    T lnarg=std::log(4*z*(1-z)*m)+2*std::log(x*y*R/(1+R*R)*2*s/(1+s*s));
    return {g,A,B,u,h,v,k,m,P,Q,L,w,lnarg};
}

inline void kernel(const T*edge,const T*Z,Result4 *accum,bool inside){
    for(int i=0;i<6;i++){
        auto o=ord[i];
        T t[6];for(int j=0;j<6;j++)t[j]=edge[o[j]];
        S G={},A={},D={},E={},B={},R={},J={};
        gg(t[0],t[1],t[2],t[3],t[4],t[5],Z[i/2],G.data(),A.data());
        delta(t[0],t[1],t[2],t[3],t[4],t[5],R.data());
        tree3(t[0],t[1],t[2],t[3],t[4],t[5],Z[i/2],D.data());
        if(inside){
            tree4(t[0],t[1],t[2],t[3],t[4],t[5],0,E.data());
            tree4(t[0],t[4],t[3],t[2],t[1],t[5],0,E.data());
            tree4(t[0],t[2],t[1],t[4],t[3],t[5],0,B.data());
            tree4(t[0],t[3],t[4],t[1],t[2],t[5],0,B.data());
            if(i%2==0)sing(t[0],t[1],t[2],t[3],t[4],t[5],J.data());
        }
        for(int j=0;j<4;j++){
            auto &qa=accum[o[0]],&gg0=accum[o[5]];
            qa[0][j]+=2*G[j];qa[1][j]+=2*(A[j]-G[j]);qa[2][j]+=G[j]/2-A[j];
            gg0[2][j]+=A[j]+G[j]/2;
            accum[6][6][j]+=G[j];accum[6][7][j]+=A[j];
            accum[6][8][j]+=D[j];accum[6][9][j]+=E[j]+B[j];
            for(int l:{0,5}){accum[o[l]][3][j]+=2*D[j];accum[o[l]][4][j]-=D[j];}
            for(int l:{1,2,3,4}){
                auto &U=accum[o[l]];
                int s=(l==1||l==4)?1:-1;
                U[1][j]+=G[j];U[2][j]+=-G[j]/4+A[j]/2+s*R[j]/4;
                U[4][j]+=D[j]/2;U[5][j]-=s*J[j]/8;
            }
            for(int l=0;l<6;l++){
                auto &U=accum[o[l]];
                T e=E[j],f=B[j];
                if(l==1||l==4)std::swap(e,f);
                if(l==0||l==5)e+=f,f=0;
                U[0][j]+=2*(e-f);U[1][j]+=-2*e+3*f;U[2][j]+=e/2-f;
            }
        }
    }
}
inline S norm4(T l){
    constexpr T c2=.5-3.28986813369645287294;
    constexpr T c3=(-1+8*1.2020569031595942854)/3;
    constexpr T c4=.25-4*1.08232323371113819152;
    return {1,l,c2+l*l/2,c3+c2*l+l*l*l/6,c4+c3*l+c2*c2/2+c2*l*l/2+sq(l*l)/24};
}
void integrate4(int sector,int chart,const std::vector<Node4>& nodes,Sum& total,int az=2){
    const bool outer=sector==5, mid=sector>=4;
    const int n=nodes.size()-1;
    const bool px=!outer&&chart==2,py=chart>0;
    const int shift=2-px-py;
    const int azorder=az>0?az:1;
    const int ab=(sector==1||sector==3)?0:2*azorder;
    const auto plain=grid4(n,1);
    T ratio=1;
    if(az<0){
        if(sector==2)ratio=std::min(1.,std::sqrt((eta-t0)/(2*t0)));
        if(sector==3)ratio=std::min(1.,std::sqrt((2*t0)/(eta-t0)));
    }
    for(int ki=0;ki<n;ki++)
    for(int bi=0;bi<n;bi++)
    for(int xi=0;xi<n+px;xi++)
    for(int yi=0;yi<n+py;yi++){
        const auto &u=nodes[xi],&v=nodes[yi],&p=nodes[ki],&beta=az?plain[bi]:nodes[bi];
        T X=u.x,Y=v.x,t=p.x,r,det;
        if(outer){
            if(chart==0)r=Y*Y*t,det=Y/X;
            else r=t*t,Y*=t,det=2*t/X;
        }else if(chart==0)r=sq(X*Y)*t,det=X*Y;
        else if(chart==1)r=sq(X*t),Y*=t,det=2*X*t;
        else r=t*t,X*=t,det=2*t;
        T b=beta.x;for(int j=1;j<azorder;j++)b*=beta.x;
        T scale=1+(ratio-1)*b;
        b=ratio*b/scale;
        auto I=image4(sector,X,Y,b,r);
        T wt=I.w*det*u.jac*v.jac*p.jac*beta.jac*(azorder*b/(scale*beta.x));
        const bool inside=xi<n&&yi<n;
        Result4 row{};
        for(int rev=0;rev<2;rev++){
            T edge[]={I.g,I.A*(rev?I.v:I.u),I.A*(rev?I.k:I.h),
                      I.B*(rev?I.u:I.v),I.B*(rev?I.h:I.k),I.m,1};
            T Z[]={I.P,rev?I.L:I.Q,rev?I.Q:I.L};
            Result4 accum[7]{};
            kernel(edge,Z,accum,inside);
            for(int h=0;h<7;h++){
                int rx=!outer&&(h==1||h==3||h==5);
                int ry=mid?(h==5):(h==(rev?3:1));
                int rr=h==0||h==3||h==4;
                int ax=outer?0:4+2*rx,ay=2+2*ry,ar=2+rr;
                int ap;
                if(chart==0){
                    if(!outer)ax+=2*ar;
                    ay+=2*ar;ap=ar;
                }else if(chart==1){
                    ax+=2*ar;ap=ay+2*ar;
                }else ap=(outer?ay:ax)+2*ar;
                T l=I.lnarg+std::log(edge[h])-1-ax*u.logt-ay*v.logt-ap*p.logt-ab*beta.logt;
                S W=mul(mul(px?u.pole[ax]:u.reg[ax],py?v.pole[ay]:v.reg[ay]),
                        mul(p.reg[ap],beta.reg[ab]));
                W=mul(W,norm4(l));
                for(int j=(h==6?6:0);j<(h==6?10:6);j++){
                    const S& a=accum[h][j];
                    for(int k=0;k<=4-shift;k++){
                        T val=0;
                        for(int b=0;b<=k;b++)val+=((b&1)?-1:1)*a[b]*W[k-b];
                        row[j][k+shift]+=val;
                    }
                }
            }
        }
        for(int j=0;j<10;j++)for(int k=0;k<5;k++)total[j][k]+=(long double)wt*row[j][k];
    }
}
Sum eval4(T angle,int n,int mapping,int az=2){
    z=angle;t0=std::sqrt(z)/(1+std::sqrt(1-z));eta=(1+t0)/2;
    auto nodes=grid4(n,mapping);
    Sum total{};
    for(int sector=0;sector<6;sector++)for(int chart=0;chart<3;chart++)
        if(sector!=5||chart!=1)integrate4(sector,chart,nodes,total,az);
    return total;
}

#ifndef V20FOUR_LIBRARY
int main(int argc,char**argv){
    if(argc<3)return 2;
    T angle=std::strtod(argv[1],nullptr);
    int n=std::atoi(argv[2]),mapping=argc>4?std::atoi(argv[4]):2;
    if(argc>3)tiny=std::strtod(argv[3],nullptr);
    if(!(angle>0&&angle<1&&n>1&&tiny>0&&tiny<1&&mapping>0&&mapping<=4))return 2;
    if(argc>5&&(std::atoi(argv[5])< -1||std::atoi(argv[5])>5))return 2;
    auto total=eval4(angle,n,mapping,argc>5?std::atoi(argv[5]):2);
    for(auto &q:total){
        for(auto x:q)std::cout<<std::setprecision(18)<<x<<' ';
        std::cout<<'\n';
    }
}
#endif
