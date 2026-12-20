// Independent fixed-angle four-body exchange integral. Input: 4-D unit cube.
// Returns -C40, 4*h_eff*C40 and direct unsymmetrized 4*h*C40_sym.
// No invariant cut. Use open Sobol points. GPL-3.0-or-later.
#include <cmath>
#include <cstddef>
#include <algorithm>
using Real=long double;
constexpr Real pi=3.141592653589793238462643383279502884L;
static inline Real exchange(Real a,Real b,Real c,Real d,Real e,Real f) {
    const Real r=a+b+d,s=b+c+f,t=d+e+f,W=(a+c+d+f)*(a*f-c*d);
    return -(2*b*(a+d)*(c+f)/(r*s)+(W+b*e*(c-a-d-f))/(r*t)
             +(-W+b*e*(a-c-d-f))/(s*t)+2*e*(b*e-(a+c)*(d+f))/(t*t))/(2*d*f);
}
static inline Real split(Real q,Real &jac,Real &rem) {
    Real a=sinl(pi*q/2),b=cosl(pi*q/2);
    jac*=pi*a*b; rem=b*b;
    return a*a;
}
extern "C" void nsref_exchange(double Z,std::size_t count,const double *pts,double *result) {
    const Real z=Z;
    Real total[3]={0,0,0};
    for(std::size_t i=0;i<count;++i,pts+=4) {
        Real jac=1,xbar,ybar,ubar;
        const Real x=split(pts[0],jac,xbar), t=split(pts[1],jac,ybar),u=split(pts[2],jac,ubar);
        const Real top=xbar/(1-z*x), y=t*top, s=z*x*y, m=xbar*ybar, A=x*(1-z*y), B=y*(1-z*x);
        const Real den=(1-z*x)*(1-z*y), U=z*m/den,V=(1-z)/den;
        const Real ct=cosl(pi*pts[3]), width=2*sqrtl(u*ubar*U*V);
        const Real v=u*V+ubar*U-width*ct,w=ubar*V+u*U+width*ct;
        const Real inv[4][4]={{0,s,A*u,A*ubar},{s,0,B*v,B*w},
                              {A*u,B*v,0,m},{A*ubar,B*w,m,0}};
        const Real factor=jac*top*x*x*y*y/2;
        Real sum[3]={0,0,0};
        for(int p=0;p<3;++p)for(int q=p+1;q<4;++q) {
            int r=0;while(r==p||r==q)++r;
            int l=6-p-q-r;
            const int map[4]={p,q,r,l};
            int perm[4]={};for(int j=0;j<4;++j) perm[map[j]]=j;
            auto at=[&](int a,int b){return inv[perm[a]][perm[b]];};
            Real a=at(0,1),b=at(0,2),c=at(0,3),d=at(1,2),e=at(1,3),f=at(2,3);
            const Real value=exchange(a,b,c,d,e,f);
            sum[0]-=value;
            sum[1]+=4*(-10.L/9+logl(d*f)/3)*value;
            sum[2]+=4*(-10.L/9+2*logl(f)/3)*value;
        }
        for(int j=0;j<3;++j)total[j]+=factor*sum[j];
    }
    for(int j=0;j<3;++j)result[j]=double(total[j]/count);
}
