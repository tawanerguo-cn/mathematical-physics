// Direct C moment, quark-ratio charts. Photon=0, pair=1,2.
#include "v20mixspin.hpp"
#include <cmath>
#include <algorithm>
#include <array>
namespace cmmix {
#ifdef CMMIX_EXT
using T=long double;
#else
using T=double;
#endif
using C=purespin::detail::C<T>;
using std::sqrt;using std::log;
constexpr T pi=3.1415926535897932384626433832795L;
inline T sq(T x){return x*x;}
inline C cis(T x){return C(std::cos(x),std::sin(x));}
inline T kernelC(T A,T B,const T*u,const T*v,const T*c,const T*s,const C&delta,T& D){
    const T a=sqrt(A),b=sqrt(B);
    C e[5][5]={};T E[5]={};
    e[0][1]=C(a*b);
    for(int k=0;k<3;k++){
        e[0][k+2]=C(c[k],s[k])*(a*sqrt(v[k]));
        e[1][k+2]=C(-b*sqrt(u[k]));
    }
    for(int k=1;k<=2;k++)e[2][2+k]=C(c[k],s[k])*sqrt(u[0]*v[k])-C(c[0],s[0])*sqrt(u[k]*v[0]);
    e[3][4]=delta;
    D=0;
    for(int i=0;i<5;i++)for(int j=i+1;j<5;j++){
        T x=e[i][j].sq();E[i]+=x;E[j]+=x;D+=x;e[j][i]=-e[i][j];
    }
    T S=0;
    for(int i=0;i<5;i++)if(E[i])for(int j=i+1;j<5;j++)if(E[j]){
        C t{};
        for(int l=0;l<5;l++)if(l!=i&&l!=j)t+=e[i][l]*e[j][l].cc();
        S+=e[i][j].sq()*t.sq()/(E[i]*E[j]);
    }
    return 3*S/D;
}
struct Pair{T val,ln;};
struct Frame {
    T r,s,u0,v0;C phi,psi;
    Frame(T R,T S,T X,T Y,T f,T p):r(R),s(S),u0(X),v0(Y),phi(cis(f)),psi(cis(p)){}
    void eval(const T*t,const T*tc,Pair*ans,double*record=nullptr,int channels=2)const{
        const T a=t[0],b=t[1],l=t[2],d=t[3];
        const T A0=tc[0],B0=tc[1];
        const C x=psi*sqrt(d),plus=C(1)+x,minus=C(1)-x;
        const T g=minus.sq(),h=plus.sq();
        const C y=(plus*minus.cc())*(1/sqrt(h*g));
        const T w=h/g;
        const C phase=y*y,ph=phase*phi;
        const T c[]={ph.r,phase.r,1},fs[]={ph.i,phase.i,0};
        T u[]={0,a/(1+l),a*l/(1+l)};
        T v[]={0,b*sq(w)/(l+sq(w)),b*l/(l+sq(w))};
        const C delta=(x*minus.cc()*minus.cc())*(-4*sqrt(u[1]*v[2])/(g*g));
        const T q=A0*B0*sq(w/((1+l)*(l+sq(w))))*16/(h*g);
        for(int j=0;j<channels;j++){
            T ar=j?1:u0,br=j?1:v0;
            const T A=A0*ar,B=B0*br;
            u[0]=j?0:A0*r;
            v[0]=j?0:B0*s;
            T D=0;
            T Cw=kernelC(A,B,u,v,c,fs,delta,D);
            T N=mixspin::tree(A,B,u,v,c,fs,delta.r,delta.i);
            const T C3=D*D*D;
            ans[j]={2*N*Cw/(A0*B0*ar*br*C3),log(q/C3)};
            if(record&&j==0){
                record[0]=A;record[1]=B;record[2]=D;record[3]=N;record[4]=Cw;
                for(int i=0;i<3;i++){
                    record[i+5]=u[i];record[i+8]=v[i];record[i+11]=c[i];record[i+14]=fs[i];
                }
            }
        }
    }
};
T P(T x){return 1-x+x*x/2;}
}
extern "C" void point(int n,const double*x,double*out){
    using namespace cmmix;
    for(int i=0;i<n;i++,x+=8,out+=21){
        Frame a(x[4],x[5],1-x[4],1-x[5],2*pi*x[6],2*pi*x[7]);
        T t[4],tc[4];for(int j=0;j<4;j++){t[j]=x[j];tc[j]=1-x[j];}
        Pair p[2];a.eval(t,tc,p,out);
        out[17]=p[0].val;out[18]=p[0].ln;out[19]=p[1].val;out[20]=p[1].ln;
    }
}
extern "C" void sample(int n,const double*x,double*out,double power,double tiny,int mode){
    using namespace cmmix;
    for(int i=0;i<n;i++,x+=8,out+=20){
        T t[6],tc[6],jac[6],ex[4];
        for(int j=0;j<6;j++){
            const T a=x[j],b=1-a;
            T q=j>=4?2:power;
            T l=std::pow(a,q),r=((mode&1)||j!=2)?sq(b):1-l;
            t[j]=l/(l+r);tc[j]=r/(l+r);
            jac[j]=((mode&1)||j!=2)?tc[j]*(q/a+2/b):q/a;
            if(j<4)ex[j]=(j==3?1:2)*log(t[j]);
        }
        Frame f(t[4],t[5],tc[4],tc[5],2*pi*x[6],2*pi*x[7]);
        const T over=P(t[4])*P(t[5]),logph=log(t[4]*t[5]);
        long double res[20]={};
        for(int flag=0;flag<16;flag++){
            T axis[4],om[4];
            for(int j=0;j<4;j++){
                axis[j]=(flag>>j&1)?t[j]:tiny;
                om[j]=(flag>>j&1)?tc[j]:1;
            }
            Pair a[2];
            f.eval(axis,om,a);
            for(int k=flag;k<16;k=(k+1)|flag){
                bool soft=!(k&4);
                if(soft&&(k&8))continue;
                const int j=__builtin_popcount(unsigned(k));
                const int slot=(k&8)?(k<15?1:2):0;
                T w=jac[4]*jac[5]/8,L=logph;
                if(soft)L-=T(2.77258872223978123766892848583270627L);
                for(int l=0;l<4;l++)if(k>>l&1){w*=jac[l]*(l==3?1:2);L+=ex[l];}
                if(__builtin_parity(unsigned(k^flag)))w=-w;
                long double y=w*a[0].val,z=w*over*a[1].val;
                for(int l=j;l<5;l++){
                    res[5*slot+l]+=(y-z);
                    if(soft&&l<=1)res[5*slot+l+3]+=(y-z)*T(1.803085354739391428099607242267175L);
                    y*=(L+a[0].ln)/(l+1-j);
                    z*=(L+a[1].ln)/(l+1-j);
                }
            }
        }
        for(int j=0;j<20;j++)out[j]=double(res[j]);
    }
}
#include "v20cmmix_interior.hpp"
