// Collected angular coefficients, all propagator masses and h,r evaluated as positive factors.
#include <cmath>
#include <quadmath.h>
#ifdef QUAD
using R=__float128;
#define LOG logq
#define SQRT sqrtq
#else
using R=long double;
#define LOG logl
#define SQRT sqrtl
#endif
// TABLES
struct pairf { R f,df,logf,logdf; };
static pairf phi(R w){
    R s=1-w,f=0,g=0;
    if(s<R(.02)){
        for(int i=23;i>=0;i--){
            f=f*s+R(1)/(2*i+1);
            g=g*s-R(1)/((2*i+1)*(2*i+3));
        }
    }else{
        R v=SQRT(s);
        f=(LOG(1+v)-LOG(w)/2)/v;
        g=(w*f-1)/(2*s);
    }
    // For an active log axis the factored Gram complement stays away from zero.
    R d=s>0?-R(.5)/SQRT(s):0;
    return {f,g,d,s>0?d*w/(2*s):0};
}
template<size_t N> static R eval(const coeff (&q)[N],const R p[6][16]){
    R v=0;
    for(auto a:q)v+=p[0][a.i]*p[1][a.j]*p[2][a.k]*p[3][a.l]*p[4][a.m]*p[5][a.n]*a.c;
    return v;
}
static void core(int kind,R z,R xcoord,R t,R s,R h,R r,double *out){
    R q=1/(1+SQRT(1-z)),X=q*xcoord,D=1-z*X,Y=(1-X)/D;
    R gamma=z*X*Y,d=1-gamma;
    if(kind==2){R tmp=X;X=Y;Y=tmp;}
    R x=t*X,y=t*Y;
    R W=z*x*y,A=x*(1-z*y),B=y*(1-z*x),m=s*(1-gamma*t),u=m*h;
    R Z=z*m/(1-z+z*m),oneZ=(1-z)/(1-z+z*m);
    R am=A+m,bm=B+m,au=A+u,bu=B+u,gram=t*t*d*d;
    R L26=u+B*(h+r*oneZ),L53=u+A*(h+r*oneZ);
    R c26=A*L26,c53=B*L53;
    R high=h+r*(A+B+W),low=h+r*W,d4=h*high+r*W;
    R p[6][16],v[6]={A,B,m,W,r,h};
    for(int k=0;k<6;k++){
        p[k][0]=1;
        for(int i=1;i<16;i++)p[k][i]=p[k][i-1]*v[k];
    }
    R b[ncoef];
// COEFFICIENTS
    R m3=(au+h*am)/2,d3=au*h*am;
    auto F=phi(d3/(m3*m3));
    R common=q*t*d*x*x*y*y/(24*D*h);
    R base,N,L,NU,LU,J0,J1,zc=0;
    R c,e,mu;
    if(kind==0){
        c=(h*am*bu+h*bm*au+r*r*m*W)/2;
        mu=(bu+h*bm)/2;e=bu*h*bm;
        zc=b[ippZ];
        base=b[ippconst]+zc*LOG(Z);
        N=b[ippS3]/m3;L=b[ippL53];
        NU=b[ippS6]/mu;LU=b[ippL26];
        J0=b[ippJ3161]/c;J1=0;
    }else{
        c=(h*am*high+au*low+r*r*m*W)/2;
        mu=(high+low)/2;e=d4;
        base=b[ipgconst];
        N=b[ipgS3]/m3;L=b[ipgL53];
        NU=b[ipgS4]/mu;LU=b[ipgL54];
        J0=(b[ipgJ3141]+(b[ipgJ3142]*m3+b[ipgJ3241]*mu)/c)/c;
        J1=2*(b[ipgJ3142]*(m3-c*mu/e)+b[ipgJ3241]*(mu-c*m3/d3))/(c*c);
        L26=h+r*(B+W+A*oneZ);
    }
    auto G=phi(e/(mu*mu)),H=phi(d3*e/(c*c));
    base+=N*F.f+NU*G.f+L*LOG(L53*L53/d3)+LU*LOG(L26*L26/e)+J0*H.f+J1*H.df;
    out[0]=double(common*base);
    out[1]=double(common*zc);
    out[2]=double(common*(N*F.logf-L));
    out[3]=double(common*(NU*G.logf-LU));
    out[4]=double(common*(J0*H.logf+J1*H.logdf));
}
extern "C" __attribute__((visibility("default"))) void batch(int kind,int n,double z,const double *a,double *o){
   for(int k=0;k<n;k++,a+=5,o+=5)core(kind,z,a[0],a[1],a[2],a[3],a[4],o);
}
