// FAf projection, after merging the two daughters and integrating the EEC delta.
#include <algorithm>
#include <cmath>
#include <array>
#ifdef _WIN32
#define API extern "C" __declspec(dllexport)
#else
#define API extern "C"
#endif
namespace npair {
#ifdef WIDE
using T=long double;
#else
using T=double;
#endif
#include "v20napair_gg.hpp"
using En=std::array<T,4>;
using Dmat=std::array<En,4>;
constexpr T cut=.56145948356688516982414321L;
constexpr T pi=3.141592653589793238462643383L;
inline T sq(T v){return v*v;}
inline T gate(T q){return q<=1?1:q>=2?0:sq(2-q)*(2*q-1);}
struct Pair {
    T v=0,d=0;
    Pair operator+(Pair b)const{return {v+b.v,d+b.d};}
    Pair operator-(Pair b)const{return {v-b.v,d-b.d};}
    Pair operator*(T f)const{return {v*f,d*f};}
};
// Three independently weighted charts with parent p=0,1,3.
using Sum=std::array<Pair,4>;
static inline void axpy(Sum&u,const Sum&v,T a){
    for(int p:{0,1,3})u[p]=u[p]+v[p]*a;
}
struct Face {
    T t,c,h,x,y,X,wr,ln,pl;
    Dmat D;
    Face(T r,T cs,T frac,T sine2): t(r),c(cs),h(1+r-2*cs*std::sqrt(r)),x(frac),y(1-x),X(x*y),
      D{{{0,1,1,t},{1,0,1,h},{1,1,0,1},{t,h,1,0}}}{
        T m=std::min({T(1),t,h});
        T a=t?gate(t/m):1;
        wr=!t?1:!a?0:a/(a+gate(h/m)+gate(1/m));
        ln=std::log(4*sine2*X*X)-1;
        pl=1-2*X;
    }
    // t*W_l with l among the removed legs. W_l uses the indicated energy fraction
    // in the second eikonal exponent only when color g is the parent.
    T dip(const Dmat&S,int l,int i,int j,T v,const En&E)const{
        T u=S[i][l],w=S[j][l];
        T f=t?t*S[i][j]/(u*w):u&&w?0:1/sq(E[l]);
        return f?f*std::exp(-cut*(u+w/v)/S[i][j]):0;
    }
    Sum local(const En&E,int l,T measure,bool avg=true)const{
        Sum out{};
        if(!wr||!measure||(!t&&l>=0&&l!=0&&l!=3))return out;
        // Triangle i omits i in the merged tetrahedron. Factor prod E^2 out.
        En tri{h/sq(E[0]),t/sq(E[1]),t*h/sq(E[2]),1/sq(E[3])};
        En rho{};
        for(int p:{0,1,3}){
            T mx=tri[p];
            for(int k=0;k<4;k++)if(k!=p)mx=std::max(mx,tri[k]*sq(std::max(x,y)));
            auto G=[&](T a){return a>0?gate(mx/a):0;};
            T num=p==3?G(tri[3]):avg?(G(tri[3]*x*x)+G(tri[3]*y*y))/2:G(tri[3]*x*x);
            if(!num)continue;
            T den=G(tri[p]);
            for(int k=0;k<4;k++)if(k!=p)den+=G(tri[k]*x*x)+G(tri[k]*y*y);
            rho[p]=num/den*(p==1?12:p==0?6:3);
        }
        if(!rho[0]&&!rho[1]&&!rho[3])return out;
        Dmat S{}; T H=0;
        for(int i=0;i<4;i++)for(int j=0;j<i;j++){
            S[i][j]=S[j][i]=D[i][j]*E[i]*E[j];
            if(i!=l&&j!=l)H+=S[i][j];
        }
        T R=E[0]*E[1]*E[2]*E[3],H2=H*H;
        T common=measure*wr*sq(R)/(H2*H);
        T logpart=ln+std::log(sq(R)/H2/H2)-std::log(H);
        // logpart = log(4 sin^2(theta) X^2 (R E_p)^2) -1 -5 log H, minus 2 log E_p
        if(l<0){
            static constexpr int perm[6][4]={{0,1,2,3},{2,3,0,1},{0,2,1,3},{1,3,0,2},{0,3,1,2},{1,2,0,3}};
            for(auto&u:perm){
                int i=u[0],j=u[1],k=u[2],n=u[3];
                if(!rho[k]&&!rho[n])continue;
                T a=S[i][j]/H,b=S[i][k]/H,d=S[i][n]/H,e=S[j][k]/H,f=S[j][n]/H,g=S[k][n]/H;
                if(!a)continue;
                T Z=(k==0&&n==3?R*(t?2*c*std::sqrt(t)-t:2*c)/H2:b*f-d*e);
                T A[2]={};
                napair_gg(a,b,d,e,f,g,Z,t?0:E[0]*E[3]/H,A);
                for(int p:{k,n})if(rho[p])out[p]=out[p]+Pair{A[0],-A[1]};
            }
            common*=4*(t?t:1)/(6*H);
        }else{
            int I[3],n=0;
            for(int i=0;i<4;i++)if(i!=l)I[n++]=i;
            for(int i=0;i<3;i++){
                int g=I[i],a=I[(i+1)%3],b=I[(i+2)%3];
                if(!rho[g]&&!rho[l])continue;
                T s=S[g][a],w=S[g][b];
                T v=(2*S[a][b]*H+s*s+w*w)/(s*w);
                Pair tree{v/3,(v+sq(s+w)/(s*w))/3};
                T minus=dip(S,l,a,b,1,E);
                if(rho[l])out[l]=out[l]+tree*(minus-dip(S,l,g,a,1,E)-dip(S,l,g,b,1,E));
                if(rho[g])out[g]=out[g]+tree*(minus-(dip(S,l,g,a,x,E)+dip(S,l,g,b,x,E)
                                                   +dip(S,l,g,a,y,E)+dip(S,l,g,b,y,E))/2);
            }
        }
        for(int p:{0,1,3})if(rho[p]){
            Pair a=out[p];T L=logpart+2*std::log(E[p]);
            out[p]=Pair{pl*a.v,pl*(a.d+L*a.v)+2*X*a.v}*(common*rho[p]);
        }
        return out;
    }
    // dlog Ei dlog Ej * EEC weight * delta(z-zij) -> du * J.
    Sum fixed(T z,int i,int j,int k,int l,int removed,T r,T u,T ub)const{
        T g=D[i][j];
        if(!g||(!t&&removed>0&&removed!=3))return {};
        En E{}; E[k]=1;E[l]=r;
        T U=(removed==k?0:D[i][k])+(removed==l?0:r*D[i][l]);
        T V=(removed==k?0:D[j][k])+(removed==l?0:r*D[j][l]);
        if(!U||!V)return {};
        T b=1-z,C=removed<0?z-g*D[k][l]*r/(U*V):z;
        if(C<=0)return {};
        E[j]=u*U*C/(b*g);
        E[i]=ub*V*C/(g*(b+u*C));
        return local(E,removed,C/(2*b*z*z*(b+u*C)));
    }
    Sum sum(T z,T r,T u,T ub,int orient)const{
        Sum total{};
        if(!wr)return total;
        for(int i=0;i<4;i++)for(int j=0;j<i;j++){
            int a=-1,b=-1;
            for(int k=0;k<4;k++)if(i!=k&&j!=k){if(a<0)a=k;else b=k;}
            for(int h=0;h<2;h++){
                int k=h?a:b,l=h?b:a;
                for(int removed:{-1,k,l})
                    axpy(total,fixed(z,orient?i:j,orient?j:i,k,l,removed,r,u,ub),1);
            }
        }
        return total;
    }
    // Compose the physical angle and the inverse energy map. The reference is
    // the x<->y average of the C-weighted raw event, without a Jacobian.
    Sum reconstruct(const En&E,int orient)const{
        Sum total{};
        for(int m=-1;m<4;m++){
            if(!t&&m>=0&&m!=0&&m!=3)continue;
            T H=0;En Q{};
            for(int i=0;i<4;i++)if(i!=m)for(int j=0;j<i;j++)if(j!=m){
                T s=D[i][j]*E[i]*E[j]; H+=s; Q[i]+=s;Q[j]+=s;
            }
            for(int i=0;i<4;i++)if(i!=m)for(int j=0;j<i;j++)if(j!=m){
                T s=D[i][j]*E[i]*E[j],z=s*H/(Q[i]*Q[j]);
                if(z<=0||z>=1)continue;
                int k=-1,l=-1;
                for(int n=0;n<4;n++)if(n!=i&&n!=j){if(k<0)k=n;else l=n;}
                if(E[k]<E[l])std::swap(k,l);
                int a=orient?i:j,b=orient?j:i;
                T U=Q[a]/E[a]-D[a][b]*E[b];
                T V=Q[b]/E[b]-D[a][b]*E[a];
                T W=m<0?D[k][l]*E[k]*E[l]:0;
                T C=z-D[a][b]*W/(U*V);
                T u=E[b]*(1-z)*D[a][b]/(U*C);
                T jac=C/(2*(1-z)*z*z*(1-z+u*C));
                axpy(total,fixed(z,a,b,k,l,m,E[l]/E[k],u,1-u),3*s*(1-z)/(H*jac));
            }
        }
        return total;
    }
    // Retain the unintegrated measurement for a local comparison.
    Sum check(const En&E)const{
        Sum total{};
        for(int l=-1;l<4;l++){
            T H=0,w=0;En Q{};
            for(int i=0;i<4;i++)if(i!=l)for(int j=0;j<i;j++)if(j!=l){
                T s=D[i][j]*E[i]*E[j]; H+=s; Q[i]+=s;Q[j]+=s;
            }
            for(int i=0;i<4;i++)if(i!=l)for(int j=0;j<i;j++)if(j!=l){
                T s=D[i][j]*E[i]*E[j];
                w+=3*s*(1-s*H/(Q[i]*Q[j]))/H;
            }
            axpy(total,local(E,l,w,false),1);
        }
        return total;
    }
};
}
using namespace npair;
// One permutation of the gg tree, used only in the four-variable cross-check.
API void napair_gluon(double*arg,double*out){
    T a[2]={};
    napair_gg(T(arg[0]),T(arg[1]),T(arg[2]),T(arg[3]),T(arg[4]),T(arg[5]),T(arg[6]),T(arg[7]),a);
    out[0]=a[0];out[1]=-a[1];
}
API void napair_check(double*e,double t,double c,double x,int orient,double*out){
    En E{e[0],e[1],e[2],e[3]};
    auto f=Face(t,c,x,1-T(c)*c);
    auto A=orient<0?f.check(E):f.reconstruct(E,orient);
    for(int p:{0,1,3}){*out++=A[p].v;*out++=A[p].d;}
}
API void napair(int n,double Z,double*node,int orient,double*out){
    for(int a=0;a<n;a++){
        T x=*node++,r=*node++,u=*node++,ub=*node++,q=*node++,v=*node++;
        T t=2*q*q,c=std::cos(pi*v),s=sq(std::sin(pi*v)),L=std::log(t),B=std::log(T(2));
        auto R=Face(t,c,x,s).sum(Z,r,u,ub,orient);
        auto A=Face(0,c,x,s).sum(Z,r,u,ub,orient);
        for(int p:{0,1,3}){
            T m=p==1?1:2;
            Pair Y=(R[p]-A[p])*(2/q);
            Y.d+=m*L*Y.v;
            Y=Y+A[p]*B; Y.d+=m*B*B*A[p].v/2;
            *out++=Y.v;*out++=Y.d;*out++=A[p].v;*out++=A[p].d;
        }
    }
}
