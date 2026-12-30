// Singlet qqQQg tree. Inputs in GeV/Q, massless, positive, final gluon last.
#include <cmath>
#include <algorithm>
#include "reference_rr.hpp"

template<class T> T pair_inv(const double *p,const double *q){
    // Use directions to retain relative accuracy in collinear limits.
    T u[3];
    for(int i=1;i<=3;i++)u[i-1]=T(p[i])/p[0]-T(q[i])/q[0];
    return T(p[0])*q[0]*(u[0]*u[0]+u[1]*u[1]+u[2]*u[2]);
}
template<class T> T tree(const double *p){
    T s[10];int l=0;
    for(int i=0;i<4;i++)for(int j=i+1;j<5;j++)s[l++]=pair_inv<T>(p+4*i,p+4*j);
    return G5(s);
}
extern "C" double real(const double *p){return tree<double>(p);}
extern "C" double real_ld(const double *p){return tree<long double>(p);}
extern "C" double real_s(const double *s){return G5(s);}
extern "C" void real_batch(int n,const double *p,double *out){
    for(int i=0;i<n;i++)out[i]=tree<double>(p+20*i);
}
extern "C" void real_batch_ld(int n,const double *p,double *out){
    for(int i=0;i<n;i++)out[i]=tree<long double>(p+20*i);
}
