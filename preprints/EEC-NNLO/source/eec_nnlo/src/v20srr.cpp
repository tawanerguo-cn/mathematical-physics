// Five-particle recoil. K chosen first, C sampled about both preimages.
#include <cmath>
#include <algorithm>
#include <array>
#include <type_traits>
#include "srr_wick.hpp"
namespace srr {
using R=long double;
constexpr R pi=3.14159265358979323846264338327950288L;
struct V{
    R x,y,z;
    V operator+(V b)const{return {x+b.x,y+b.y,z+b.z};}
    V operator-(V b)const{return {x-b.x,y-b.y,z-b.z};}
    V operator*(R w)const{return {w*x,w*y,w*z};}
    R dot(V b)const{return x*b.x+y*b.y+z*b.z;}
    V cross(V b)const{return {y*b.z-z*b.y,z*b.x-x*b.z,x*b.y-y*b.x};}
    R sq()const{return dot(*this);}
};
R ang(V a,V b){return (a-b).sq()/4;}
const V A{0,0,1},ex{1,0,0};
V rotor(V axis,R t,R v){
    V p=axis.cross(fabsl(axis.z)>.75L?ex:A);
    p=p*(1/sqrtl(p.sq()));
    R h=1-t,w=1/(t*t+h*h);
    return axis*((h*h-t*t)*w)+(p*cosl(2*pi*v)+axis.cross(p)*sinl(2*pi*v))*(2*t*h*w);
}
template<int N> V draw(const V (&axes)[N],R t,R v,R&weight){
    int i=std::min(int(t*N),N-1);
    V u=rotor(axes[i],t*N-i,v);
    R g=0;
    for(auto x:axes){
        R h=sqrtl(ang(x,u)*ang(x,u*(-1)));
        g+=1/(2*h*(1+2*h));
    }
    weight*=N/g;
    return u;
}
V pull(V x,V K,R l){
    R t=ang(x,K),s=ang(x,K*(-1)),h=l*l*t;
    return ((x-K*x.dot(K))*l+K*(s-h))*(1/(s+h));
}
struct Shape{
    R z,P,L,H,D,e,common,scale;
    V B,K,C;
    R AK,BK,CK,DK,ac,ad,bc,bd,Ac,Ad,Bc,Bd;
    R risk;
    void finish(){
        const V J=C*(-1);
        const V f=pull(A,K,L),g=pull(B,K,L);
        AK=ang(A,K);BK=ang(B,K);CK=ang(C,K);DK=ang(J,K);
        Ac=ang(A,C);Ad=ang(A,J);Bc=ang(B,C);Bd=ang(B,J);
        R s=ang(A,K*(-1))+L*L*AK,t=ang(B,K*(-1))+L*L*BK;
        ac=s*ang(f,C);ad=s*ang(f,J);bc=t*ang(g,C);bd=t*ang(g,J);
        H=1-P;D=sqrtl(1-z*H);e=1-L*L;
        common=H*H*H*H*H*P*e/128;
        risk=std::min({AK,BK,CK,DK,ac,ad,bc,bd,Ac,Ad,Bc,Bd,P,L*L,e*e,H});
    }
    void make(R zz,const double *u){
        z=zz;P=u[0]*R(u[0]);L=u[1];
        R Z=z*P/(1-z+z*P);
        B={2*sqrtl(Z*(1-Z)),0,1-2*Z};
        scale=4*R(u[0])*L;
        V KA[]={A,B};
        K=draw(KA,u[2],u[3],scale);
        V CA[]={A,B,K,pull(A,K,L),pull(B,K,L)};
        C=draw(CA,u[4],u[5],scale);
        finish();
    }
    void direct(const double *u){
        z=u[0];P=u[1];L=u[2];scale=1;
        B={u[3],u[4],u[5]};C={u[6],u[7],u[8]};K={u[9],u[10],u[11]};
        finish();
    }
};
template<class X>X part(X a,X b,X c,X d,X e,X f){
    return ((a+b+e+f)*(a*f-b*e-c*d)-2*b*(a+d)*(f+c)+2*e*c*d)/(a*f*(b+c+f)*(a+b+d));
}
template<class X>X born(X a,X b,X c,X d,X e,X f){
    return part(a,b,c,d,e,f)-part(a,d,e,b,c,f)-part(a,c,b,e,d,f)+part(a,e,d,c,b,f);
}
template<class X>void kernel(const Shape& g,const X& w,const X& p,const X& wt,X *v){
    using T=std::conditional_t<std::is_same_v<X,R>,R,double>;
    X r=1/(w+T(g.D)*p),s=1/(p+T(g.D)*w);
    X U=T(g.D*g.H)*w*s,W=T(g.D*g.H)*p*r;
    X h=U*T(g.e*g.AK),i=W*T(g.e*g.BK);
    X k=(w/w)*T(g.e*g.P*g.CK),m=(w/w)*T(g.e*g.P*g.DK);
    X ac=U*T(g.ac),ad=U*T(g.ad),bc=W*T(g.bc),bd=W*T(g.bd);
    X Ac=U*T(g.Ac),Ad=U*T(g.Ad),Bc=W*T(g.Bc),Bd=W*T(g.Bd);
    X S=T(g.z*g.H*g.H)*w*p*r*s,P=(w/w)*T(g.P),cd=(w/w)*T(g.P*g.L*g.L);
    X same[]={S,ac,ad,h,bc,bd,i,cd,k,m};
    X cross[]={ac,S,ad,h,bc,cd,k,bd,i,m};
    X qg[]={h,ac,ad,S,k,m,i,cd,bc,bd};
    X sub1=-4*(Ac/(h*k)-Ad/(h*m)-Bc/(i*k)+Bd/(i*m))*born(S,Ac,Ad,Bc,Bd,P);
    X sub2=-4*(S/(h*i)-Ad/(h*m)-Bc/(k*i)+P/(k*m))*born(Ac,S,Ad,Bc,P,Bd);
    X t=T(g.common*g.scale)*wt*w*w*p*p*r*r*r*s*s*s;
    v[0]=2*t*(singlet_tree(same)-sub1);
    v[1]=4*t*(singlet_tree(cross)-sub2);
    v[2]=4*t*singlet_tree(qg);
    v[3]=t;
}
#if defined(__AVX512F__)
constexpr int N=8;
#elif defined(__AVX2__)
constexpr int N=4;
#else
constexpr int N=2;
#endif
using W=double __attribute__((vector_size(sizeof(double)*N),aligned(8)));
void fast(const Shape&g,int n,const double*q,R* sums){
    for(int i=0;i<n;i+=N){
        W x{},y{},z{},v[4];
        for(int j=0;j<N;j++){
            x[j]=i+j<n?q[3*(i+j)]:.5;
            y[j]=i+j<n?q[3*(i+j)+1]:.5;
            z[j]=i+j<n?q[3*(i+j)+2]:0;
        }
        kernel(g,x,y,z,v);
        for(int h=0;h<4;h++)for(int j=0;j<N;j++)sums[h]+=v[h][j];
    }
}
void slow(const Shape&g,int n,const double*q,R*sums){
    for(int i=0;i<n;i++){
        R v[4];
        kernel(g,R(q[3*i]),R(q[3*i+1]),R(q[3*i+2]),v);
        for(int h=0;h<4;h++)sums[h]+=v[h];
    }
}
extern "C" void batch(int m,double z,const double*u,int n,const double*q,double*out,int mode,double risk){
    for(int j=0;j<m;j++,out+=5){
        Shape g;
        if(mode&2)g.direct(u+12*j);else g.make(z,u+6*j);
        R sums[4]{};
        bool alarm=(mode&1)||g.risk<risk;
        if(!alarm){
            fast(g,n,q,sums);
            for(int h=0;h<3;h++)if(!(fabsl(sums[h])<50)){alarm=true;break;}
        }
        if(alarm){
            for(auto&x:sums)x=0;
            slow(g,n,q,sums);
        }
        for(int h=0;h<4;h++)out[h]=sums[h];
        out[4]=alarm;
    }
}
}
