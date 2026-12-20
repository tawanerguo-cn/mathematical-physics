// Fixed measured angle. Invariants built directly in the timelike recoil rest frame.
// Independent of the Lorentz implementation of singlet_fixed.py.
#include <cmath>
#include <algorithm>
#include "singlet_eik_wick.hpp"
using R=long double;
static const R pi=acosl(-1);
struct V{
    R x,y,z;
    V operator+(V a)const{return {x+a.x,y+a.y,z+a.z};}
    V operator-(V a)const{return {x-a.x,y-a.y,z-a.z};}
    V operator*(R h)const{return {x*h,y*h,z*h};}
    V cross(V a)const{return {y*a.z-z*a.y,z*a.x-x*a.z,x*a.y-y*a.x};}
    R dot(V a)const{return x*a.x+y*a.y+z*a.z;}
    R sq()const{return dot(*this);}
};
const V ez={0,0,1},ex={1,0,0};
R angular(V a,V b){return (a-b).sq()/4;}
V direction(V axis,R z,R phi){
    V n=axis.cross(fabsl(axis.z)<.9L?ez:ex);
    n=n*(1/sqrtl(n.sq()));
    return axis*(1-2*z)+(n*cosl(phi)+axis.cross(n)*sinl(phi))*(2*sqrtl(z*(1-z)));
}
V mixture(const V axis[4],R u,R v,R &weight){
    int i=int(4*u);
    R h=4*u-i;
    V d=direction(axis[i],h*h,2*pi*v);
    R norm=0;
    for(int j=0;j<4;++j)norm+=1/sqrtl(angular(d,axis[j]));
    weight*=8/norm;
    return d;
}
R primitive(R a,R b,R c,R d,R e,R f){
    return ((a+b+e+f)*(a*f-b*e-c*d)-2*b*(a+d)*(f+c)+2*e*c*d)/(a*f*(b+c+f)*(a+b+d));
}
R born(R a,R b,R c,R d,R e,R f){
    return primitive(a,b,c,d,e,f)-primitive(a,d,e,b,c,f)
           -primitive(a,c,b,e,d,f)+primitive(a,e,d,c,b,f);
}
extern "C" void eik_real(int count,const double *s,double *out){
    for(int j=0;j<count;++j,s+=10){
        R p[10];
        for(int i=0;i<10;++i)p[i]=s[i];
        out[j]=singlet_tree(p);
    }
}
extern "C" void eik_angle(int count,double zz,const double *v,double *out){
    R z=zz;
    for(int j=0;j<count;++j,v+=7,out+=4){
        // t scanned linearly, y clustered at its upper end, lambda=sqrt(1-x).
        R t=v[0],g=v[1],l=v[4],x=1-l*l;
        R ym=(1-t)/(1-z*t),y=ym*(1-g*g),P=(1-t)*g*g;
        R S=z*t*y,U=t-S,W=y-S,Z=P*S/(U*W);
        V A=ez,B={2*sqrtl(Z*(1-Z)),0,1-2*Z};
        R weight=2*g*ym*(t*y)*(t*y)/2 * (2*l)*P*x/64;
        V axes[]={A,A*(-1),B,B*(-1)};
        V C=mixture(axes,v[2],v[3],weight);
        V D=C*(-1);
        V refs[]={A,B,C,D};
        V K=mixture(refs,v[5],v[6],weight);
        R a=angular(C,K),b=angular(D,K);
        R h=x*U*angular(A,K),i=x*W*angular(B,K),k=x*P*a,m=x*P*b;
        R Ac=U*angular(A,C),Ad=U*angular(A,D),Bc=W*angular(B,C),Bd=W*angular(B,D);
        R E=a+l*l*b,F=b+l*l*a;
        V Cp=(C*l+K*((1-l)*(1-l)*C.dot(K)/2-x/2))*(1/E);
        V Dp=(D*l+K*((1-l)*(1-l)*D.dot(K)/2-x/2))*(1/F);
        R ac=U*E*angular(A,Cp),ad=U*F*angular(A,Dp);
        R bc=W*E*angular(B,Cp),bd=W*F*angular(B,Dp),cd=P*l*l;
        R same[]={S,ac,ad,h,bc,bd,i,cd,k,m};
        R cross[]={ac,S,ad,h,bc,cd,k,bd,i,m};
        R qg[]={h,ac,ad,S,k,m,i,cd,bc,bd};
        R s1=-4*(Ac/(h*k)-Ad/(h*m)-Bc/(i*k)+Bd/(i*m));
        R s2=-4*(S/(h*i)-Ad/(h*m)-Bc/(k*i)+P/(k*m));
        out[0]=weight*2*(singlet_tree(same)-s1*born(S,Ac,Ad,Bc,Bd,P));
        out[1]=weight*4*(singlet_tree(cross)-s2*born(Ac,S,Ad,Bc,P,Bd));
        out[2]=weight*4*singlet_tree(qg);
        out[3]=weight;
    }
}
