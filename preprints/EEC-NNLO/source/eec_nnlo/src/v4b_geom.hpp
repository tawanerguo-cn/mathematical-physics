// Common sector geometry for tree and loop.
#pragma once
#define EXCH_LIBRARY
#include "exch.cpp"
#ifdef EXTENDED
using T=long double;
#else
using T=double;
#endif
inline T sq(T x){return x*x;}
T z,t0,eta,tiny=1e-15L;
struct Geometry { T g,a,b,u,h,v,k,m,P,Q,L,w,arg; };
inline Geometry geometry(int sector,T X,T Y,T beta,T r){
    // X soft, Y collinear. beta angular, r second detector energy ratio.
    T t,R,s,jac,dr;
    if(sector<4){
        t=t0*X;
        T slope=(sector&2)?eta-t0:-t0;
        dr=X*slope*Y*((sector&1)?beta:1);
        R=t+dr;
        s=Y*((sector&1)?1:beta);
        jac=t0*X*fabsl(slope)*Y;
    }else if(sector==4){
        t=t0*X*Y;R=eta*X;dr=R-t;s=beta;jac=t0*eta*X;
    }else{
        t=t0*Y;R=eta+(1-eta)*X;dr=R-t;s=beta;jac=t0*(1-eta);
    }
    T m=4*(1-z)/z*sq(t/(1-t*t));
    T disc=sqrtl(sq(1-r)+4*r*(1-z+z*m));
    T x=2*(1-m)/(1+r+disc),y=x*r,g=z*x*y;
    T a=x-g,b=y-g;
    T den=(1+R*R)*(1+t*t),ang=4*R*t*s*s/(1+s*s);
    T u=(sq(dr)+ang)/den,v=(sq(R+t)-ang)/den;
    T h=1-u,k=(sq(1-R*t)+ang)/den;
    T P=-4*a*b*R*t*(1-s*s)/((1+s*s)*den);
    T Q=a*b*(u*v-(dr*(R+3*t-4*t*t*(R+t)/(1+t*t))-ang)/den);
    T L=a*b*(4*sq(t/(1+t*t))-u*k);
    T J=4*sq(x*y)*x/(2*disc)*2*m*(1+t*t)/(t*(1-t*t))*jac;
    T w=J*2*R/sq(1+R*R)*2/(1+s*s)*X*Y/pi;
    T arg=4*z*(1-z)*m*sq(x*y*R/(1+R*R)*2*s/(1+s*s)/(X*X*Y));
    return {g,a,b,u,h,v,k,m,P,Q,L,w,arg};
}
std::vector<Point> grid(int n,int d){
    auto P=gauss(n);
    for(auto &p:P){
        if(d<0){
            T x=p.x,y=p.y;
            if(d==-2){p.x=x*x*(1+2*y);p.w*=6*x*y;}
            if(d==-3){p.x=x*x*x*(1+3*y+6*y*y);p.w*=30*sq(x*y);}
            if(d==-4){p.x=sq(x*x)*(1+4*y+10*y*y+20*y*y*y);p.w*=140*sq(x*y)*x*y;}
            p.y=1-p.x;continue;
        }
        T h=powl(p.x,d);
        p.w*=d*h/p.x;p.x=h;p.y=1-h;
    }
    return P;
}
