// Deterministic kernel for randomized QMC in Python. All factors except kappa.
#include <cmath>
#include <algorithm>
#include <array>
#include "reference_rr.hpp"
using std::sqrt;
template<class T> struct Vec {
    T x,y,z;
    Vec operator+(Vec q)const{return{x+q.x,y+q.y,z+q.z};}
    Vec operator-(Vec q)const{return{x-q.x,y-q.y,z-q.z};}
    T dot(Vec q)const{return x*q.x+y*q.y+z*q.z;}
    T norm2()const{return dot(*this);}
    Vec cross(Vec q)const{return {y*q.z-z*q.y,z*q.x-x*q.z,x*q.y-y*q.x};}
    Vec operator*(T a)const{return {x*a,y*a,z*a};}
};
template<class T> T topo(T a,T b,T c,T d,T e,T f){
    return ((a+b+e+f)*(a*f-b*e-c*d)-2*b*(a+d)*(f+c)+2*e*c*d)/((b+c+f)*(a+b+d));
}
template<class T> T gs(T a,T b,T c,T d,T e,T f){
    return (topo(a,b,c,d,e,f)-topo(a,d,e,b,c,f)-topo(a,c,b,e,d,f)+topo(a,e,d,c,b,f))/(a*f);
}
template<class T> void fill(T sij,T ei,T ej,T coeff,T *out){
    // ei=2E_i/Q. Base observable inclusive=1, C-parameter=6z(1-z).
    T z=sij/(ei*ej),u=1-z,base=coeff*3*sij*u;
    out[2]+=base;
    T zp=base;
    constexpr int binom[9]={1,8,28,56,70,56,28,8,1};
    T yp[9]={1};
    for(int j=0;j<8;j++)yp[j+1]=yp[j]*u;
    for(int k=0;k<9;k++){
        out[k+3]+=zp*yp[8-k]*(9*binom[k]);
        zp*=z;
    }
}

template<class T> void calc(const double *v,double *result,int variant){
    const T pi=3.141592653589793238462643383279502884L;
    T a=v[0],b=v[1],r=v[2],s=v[3],f=v[4],x=v[5],h=v[6],y=v[7];
    if(a+b>1){a=1-a;b=1-b;}
    T p=sqrt((1-a-b)*(1+a+b)*(1-a+b)*(1+a-b))/2;
    T E=(1+a*a-b*b)/2,F=1-E;
    T j=4*a*b*p;
    // Integrable singularities also occur at small inter-line angles.
    // Extra density near r,s endpoints covers both line reversals.
    if(variant==3){
        j*=pi*pi*std::sin(pi*r)*std::sin(pi*s)/4;
        r=std::sin(pi*r/2);r*=r;
        s=std::sin(pi*s/2);s*=s;
    }
    T c=2*r-1,d=2*s-1;
    T u=a*sqrt(r*(1-r)),t=b*sqrt(s*(1-s));
    T tx=t*std::cos(2*pi*f),ty=t*std::sin(2*pi*f);
    T en[4]={E+p*c,E-p*c,F+p*d,F-p*d}; // twice the particle energy
    Vec<T> leg[4]={{2*u,0,p+E*c},{-2*u,0,p-E*c},{2*tx,2*ty,-p-F*d},{-2*tx,-2*ty,-p+F*d}};
    for(int i=0;i<4;i++)leg[i]=leg[i]*(1/en[i]);
    int l=int(4*h);
    Vec<T> axis=leg[l],basis;
    if(std::abs(axis.x)<=std::min(std::abs(axis.y),std::abs(axis.z)))basis={1,0,0};
    else if(std::abs(axis.y)<=std::abs(axis.z))basis={0,1,0};
    else basis={0,0,1};
    Vec<T> e=axis.cross(basis);e=e*(1/sqrt(e.norm2()));
    T z=(4*h-l)*(4*h-l);
    Vec<T> n=axis*(1-2*z)+(e*std::cos(2*pi*y)+axis.cross(e)*std::sin(2*pi*y))*(2*sqrt(z*(1-z)));
    T wx=1;
    if(variant==0||variant==3){wx=2*x;x*=x;}
    if(variant==2){wx=1.5*sqrt(x);x*=sqrt(x);}
    T omx=1-x;
    T ss[10],st[6],sk[4],xx[5];xx[4]=x;
    T rho=0;
    for(int i=0;i<4;i++){
        T ang=(leg[i]-n).norm2()/4;
        if(i==l)ang=z;
        rho+=1/sqrt(ang);
        sk[i]=x*en[i]*ang;
        xx[i]=omx*en[i]+sk[i];
    }
    int m=0,k=0;
    for(int i=0;i<4;i++){
        for(int t=i+1;t<4;t++){
            T bij=en[i]*en[t]*(leg[i]-leg[t]).norm2()/4;
            if(i==0&&t==1)bij=a*a;
            if(i==2&&t==3)bij=b*b;
            st[m++]=bij;ss[k++]=omx*bij;
        }
        ss[k++]=sk[i];
    }
    T b4=gs(st[0],st[1],st[2],st[3],st[4],st[5]);
    T soft=-4*omx*(st[1]/(sk[0]*sk[2])-st[2]/(sk[0]*sk[3])-st[3]/(sk[1]*sk[2])+st[4]/(sk[1]*sk[3]));
    T w=j*wx*(8/rho)*x*omx*omx/64;
    T R=G5(ss)*w,B=soft*b4*w;
    T out[12]={j,R-B};
    k=m=0;
    for(int i=0;i<4;i++){
        for(int t=i+1;t<5;t++){
            fill(ss[k++],xx[i],xx[t],R,out);
            if(t!=4)fill(st[m++],en[i],en[t],-B,out);
        }
    }
#ifdef SINGLET_CONTACT
    T w5=0,w4=0;
    for(int i=0;i<5;i++)w5+=xx[i]*xx[i]/4;
    for(int i=0;i<4;i++)w4+=en[i]*en[i]/4;
    out[3]=R*w5-B*w4;
    out[4]=R*(w5-T(1)/3)-B*(w4-T(1)/3);
    out[5]=0;
    for(int i=0;i<10;i++)out[5]+=R*ss[i]/2;
    for(int i=0;i<6;i++)out[5]-=B*st[i]/2;
#endif
    for(int i=0;i<12;i++)result[i]=out[i];
}
extern "C" void rr_mom(int n,const double *v,double *out,int variant,int ld){
    for(int i=0;i<n;i++){
        if(ld)calc<long double>(v+8*i,out+12*i,variant);
        else calc<double>(v+8*i,out+12*i,variant);
    }
}
