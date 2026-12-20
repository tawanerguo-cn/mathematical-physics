// Fixed inverted pair. Photon 0, gluons i=1 and j=2.
// PP radial (row U, row V, odds u_j/u_i, disk d).
// P0 radial (V, photon odds, u_j/u_i, d).
// Pi radial (j soft/endpoint, j direction, photon v, d).
#include "v20mixspin.hpp"
#include <array>
#include <cmath>
#include <algorithm>
#ifdef _WIN32
#define API extern "C" __declspec(dllexport)
#else
#define API extern "C"
#endif
namespace mixreal{
using std::sqrt;using std::log;using std::log1p;using std::expm1;
#ifdef LONG
using T=long double;
#else
using T=double;
#endif
constexpr T pi=3.14159265358979323846264338327950288L;
constexpr int rate[12][4]={{2,2,2,1},{2,1,2,1},{1,1,2,1},{2,1,2,1},{2,2,2,1},{2,2,1,1},{2,3,1,1},{1,3,1,1},{2,2,1,1},{2,3,1,1},{2,2,1,1},{2,3,1,1}};
inline T sq(T x){return x*x;}
inline T cb(T x){return x*x*x;}
inline T pw(T x,int j){return j==1?x:j==2?sq(x):cb(x);}
struct Res{T val,ln;};
struct Dir{
    T h,k,m,n,u;
    Dir(T a,T b):h(std::cos(a)),k(std::sin(a)),m(std::cos(b)),n(std::sin(b)),u(a/pi-1){}
};
// d^2 w / (pi |w| |1-w|^2) = dd/d dpsi/(2pi).
struct Disk{
    T w,c,s,re,im,fac;
    Disk(T d,const Dir &f){
        const T x=sqrt(d)*f.m,y=sqrt(d)*f.n;
        const T den=sq(1-x)+sq(y),num=sq(1+x)+sq(y);
        w=num/den;
        c=(sq(1-d)-4*sq(y))/(num*den);
        s=4*(1-d)*y/(num*den);
        re=-4*(x*(1+d)-2*d)/sq(den);
        im=-4*y*(1-d)/sq(den);
        fac=16/(num*den); // |1-w|^2/(d |w|)
    }
};

Res sample(T z,int chart,const T*r,T p,const Dir&f,double*rec=nullptr,int mode=0){
    const T x=r[0],y=r[1],l=r[2],d=r[3];
    const Disk g(d,f);
    T wt=1/(2*z*z*(1-z));
    T U,V,A,B,M,H,mass,reg,ar;
    T c[3]={f.h,g.c,1},s[3]={f.k,g.s,0},u[3],v[3];
    if((mode&8)||chart>=8){
        c[0]=f.h*g.c-f.k*g.s;
        s[0]=f.k*g.c+f.h*g.s;
    }
    T C=1,W=1,h1=0,h2=0;
    // Exact support a + b cos(phi_0) + e sin(phi_0) > 0.
    auto phase=[&](T a,T b,T e){
        if(!(mode&32))return true;
        T norm=sqrt(b*b+e*e);
        if(norm==0)return a>0;
        if(a<=-norm)return false;
        const T cut=a>=norm?pi:std::acos(-a/norm);
        wt*=cut/pi;
        const T t=f.u*cut,C0=std::cos(t),S0=std::sin(t);
        c[0]=(b*C0-e*S0)/norm;s[0]=(e*C0+b*S0)/norm;
        return true;
    };
    if(chart<=4){
        if(chart<=2){
            U=chart==2?1-x/2:x/2;
            V=chart>=1?1-y/2:y/2;
            u[0]=chart==2?x/2:1-x/2;
            v[0]=chart>=1?y/2:1-y/2;
            wt*=2*(chart==1?2:1)/((1-x/2)*(1-y/2));
        }else{
            U=1;V=x;B=1-x;
            wt*=4/B;
            W=chart==3?1/(1+y):y/(1+y);
        }
        u[1]=U/(1+l);u[2]=l*u[1];
        T b=V/(l+sq(g.w));v[1]=b*sq(g.w);v[2]=l*b;
        h1=sqrt(u[1]*v[1])*c[1]+sqrt(u[2]*v[2]);
        h2=sqrt(u[1]*v[1])*s[1];
        if(chart<=2){
            T R=sqrt(u[0]*v[0]);
            if(!phase(h1*h1+h2*h2+R*R-(1-z),2*R*h1,2*R*h2))return {0,0};
            h1+=sqrt(u[0]*v[0])*c[0];h2+=sqrt(u[0]*v[0])*s[0];
            ar=(sq(h1)+sq(h2)-(1-z))/(1-z);
        }else{
            const T E=B+u[1]*v[2]*g.fac*d*g.w;
            T F=-2*z*sqrt(y)/(1+y);
            if(!phase(z-E*W,F*h1,F*h2))return {0,0};
            C=1-2*sqrt(y)/(1+y)*(h1*c[0]+h2*s[0]);
            ar=(z*C-E*W)/((1-z)*C);
        }

    }else{
        T R=0,J=0;
        if(chart==10){
            T k=sq(g.w)*y;
            R=1+x*std::max(T(0),2*k-1);
            V=x/R;U=k*V;
            wt*=4/((1-U)*R);
        }else if(chart==11){
            T k=y/(2*sq(g.w));
            R=1+x*std::max(T(0),k-1);
            U=x/(2*R);V=k*x/R;
            wt*=4/((1-U)*R);
        }else if(chart==8){
            V=x;R=1-x;J=R+x*y*sq(g.w);
            U=x*y*sq(g.w)/J;
        }else if(chart==9){
            U=x;J=1-x;R=J*sq(g.w)+x*y;
            V=x*y/R;
        }else if(chart==5){
            U=x*y/2;V=x;wt*=4/(1-U);
        }else if(chart==6){
            U=x/2;V=x*y;wt*=4/(1-U);
        }else{
            U=1-x/2;V=y;wt*=4/U;
        }
        u[0]=chart==7?x/2:chart==8?(1-x)/J:1-U;
        // In chart 11 a point near chi=-1 can have 1-V below a machine ulp.
        // Preserve the raw complement in the boost and quark denominators.
        const T D=chart==9?J*sq(g.w)/R:chart==11&&R>1?(1-x)/R:1-V;
        v[0]=D*l;
        B=D*(1-l);
        wt*=(chart==8||chart==9)?4/((1-x)*(1-l)):1/B;
        u[2]=U;v[2]=V;
        T k=V*sq(g.w);
        W=k/(U+k);
        T P=sqrt(U*V),R0=sqrt(u[0]*v[0]),Y=z*sqrt(k*U)/(U+k);
        if(!phase(z-2*Y*P*c[1]-W*(1-P*P-R0*R0),2*R0*(W*P-Y*c[1]),-2*R0*Y*s[1]))return {0,0};
        h1=P+R0*c[0];h2=R0*s[0];
        C=1-2*sqrt(k*U)/(U+k)*(h1*c[1]+h2*s[1]);
        const T E=B+sq(sqrt(U*v[0])*c[0]-sqrt(V*u[0]))+U*v[0]*sq(s[0]);
        ar=(z*C-E*W)/((1-z)*C);
    }
    if(ar<=0)return {0,0};
    T lm=log1p(ar),b=expm1((1-p)*lm);
    H=z*(1+ar)*C/W;
    A=C*expm1(p*lm)/W;
    if(chart<=2)B=b;
    else if(chart<=4){u[0]=b*(chart==3?y:1/y);v[0]=b;}
    else{u[1]=b*U/(V*sq(g.w));v[1]=b;}
    T dt=sqrt(u[1]*v[2]);
    T N=mixspin::tree(A,B,u,v,c,s,dt*g.re,dt*g.im);
    T q=u[0]*v[0]*u[1]*v[1]*u[2]*v[2]*g.fac/cb(H);
    q/=pw(x,rate[chart][0])*pw(y,rate[chart][1])*pw(l,rate[chart][2]);

    if(rec){
        rec[0]=A;rec[1]=B;rec[2]=H;rec[3]=N;
        for(int i=0;i<3;i++){rec[4+i]=u[i];rec[7+i]=v[i];rec[10+i]=c[i];rec[13+i]=s[i];}
        rec[16]=wt;rec[17]=lm;
    }
    return {wt*lm*N/cb(H),log(q)};
}
API void point(double z,int chart,int n,const double*data,double*out,int mode) {
    for(int i=0;i<n;i++,data+=7,out+=20){
        T v[4]={T(data[0]),T(data[1]),T(data[2]),T(data[3])};
        Dir f(T(data[5])*2*pi,T(data[6])*2*pi);
        Res a=sample(z,chart,v,data[4],f,out+2,mode);
        out[0]=a.val;out[1]=a.ln;
    }
}
API void sum(double z,int chart,int n,const double*data,double*out,double tiny,double power,int split,int mode){
    const int*e=rate[chart];
    for(int i=0;i<n;i++,data+=7,out+=split?80:5){
        T v[4],r[4],p=data[4];
        Dir f(T(data[5])*2*pi,T(data[6])*2*pi);
        T lx[4],fac[4],ct=1;
        for(int j=0;j<4;j++){
            T t=data[j];
            r[j]=std::pow(t,power);
            fac[j]=e[j]*power/t;
            if(((mode&2)&&j==3)||((mode&4)&&j<3)){
                T h=r[j]+sq(1-t);
                r[j]/=h;fac[j]=e[j]*(1-t)/h*(power*(1-t)/t+2);
            }
            if((mode&64)&&j==1&&z<.5&&(chart==4||chart==7||chart==11)){
                // Place the recoil support W~z in the interior as z decreases.
                const T h=1-(1-z)*r[j];
                r[j]*=z/h;fac[j]/=h;
            }
            lx[j]=e[j]*log(r[j]);
            ct/=e[j];
        }
        long double ans[80]={};
        for(int flag=0;flag<16;flag++){
            if((mode&1)&&chart==7&&!(flag&1))continue;
            if((mode&1)&&(chart==6||chart==7||chart==9||chart==11)&&!(flag&2))continue;
            for(int j=0;j<4;j++)v[j]=flag>>j&1?r[j]:tiny;
            Res a=sample(z,chart,v,p,f,nullptr,mode);
            if(!a.val)continue;

            for(int k=flag;k<16;k=(k+1)|flag){
                int j=__builtin_popcount(unsigned(k));
                T w=ct*a.val,L=a.ln;
                const int softbit=chart<=4?4:chart>=8?1:0;
                const bool angular=(mode&8)&&softbit&&!(k&softbit);
                if(angular){
                    if(k&8)continue;
                    L-=T(2.77258872223978123766892848583270627L);
                }
                if((mode&1)&&chart>=5){
                    if(!(k&4))continue;
                    if(!(flag&4))w*=1-r[2]+sq(r[2])/2;
                }
                for(int l=0;l<4;l++)if(k>>l&1){w*=fac[l];L+=lx[l];}
                if(__builtin_parity(unsigned(k^flag)))w=-w;
                for(int l=j;l<5;l++){
                    const int idx=l+(split?k*5:0);
                    ans[idx]+=w;
                    if(angular&&l<=1)ans[idx+3]+=w*T(1.803085354739391428099607242267175L);
                    w*=L/(l+1-j);
                }
            }
        }
        for(int j=0;j<(split?80:5);j++)out[j]=ans[j];
    }
}
}
