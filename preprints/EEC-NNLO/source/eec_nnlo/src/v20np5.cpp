// The three flavour-independent pair faces with all terms at a common retained energy.
#include <array>
#include <algorithm>
#include <cmath>
#ifdef _WIN32
#define API extern "C" __declspec(dllexport)
#else
#define API extern "C"
#endif
namespace np5 {
#ifdef WIDE
using T=long double;
#else
using T=double;
#endif
constexpr T pi=3.14159265358979323846264338L,cut=.56145948356688516982414321L;
using E4=std::array<T,4>;
using Inv=std::array<E4,4>;
inline T sq(T x){return x*x;}
inline T gate(T x){return x<=1?1:x>=2?0:sq(2-x)*(2*x-1);}
#include "v20np5_gg.hpp"
#include "v20angpair_k.hpp"
struct J{
    T v,d;
    J(T p=0,T q=0):v(p),d(q){}
    J operator+(J a)const{return {v+a.v,d+a.d};}
    J operator-(J a)const{return {v-a.v,d-a.d};}
    J operator*(T a)const{return {v*a,d*a};}
    J operator*(J a)const{return {v*a.v,v*a.d+d*a.v};}
    J operator-()const{return {-v,-d};}
    J logmul(T l)const{return {v,d+v*l};}
    J& operator+=(J a){v+=a.v;d+=a.d;return *this;}
};
using Colors=std::array<J,3>;
using Sum=std::array<Colors,4>;
static void axpy(Sum&dst,const Sum&v,T a){
    for(int p:{0,1,3})for(int i=0;i<3;i++)dst[p][i]+=v[p][i]*a;
}
struct Split{
    J F,delta,bx,by,hq,hg;
    bool active=false;
};
struct Face{
    T t,c,h,x,y,X,ln,wr,g0;
    J q0{-1.5,.5},qx,qy;
    Inv D;
    Face(T tt,T cc,T fraction,T s2):t(tt),c(cc),h(1+t-2*c*std::sqrt(t)),
        x(fraction),y(1-x),X(x*y),ln(std::log(4*s2)-1),g0(-2+X),
        qx(2/y-2+y,y),qy(2/x-2+x,x),
        D{{{0,1,1,t},{1,0,1,h},{1,1,0,1},{t,h,1,0}}}{
        T m=std::min({T(1),t,h});
        if(!t)wr=1;
        else if(t>=2*m)wr=0;
        else wr=gate(t/m)/(gate(t/m)+gate(h/m)+gate(1/m));
    }
    // All three rho's have identical candidate pairs. The candidate omitting
    // p is rescaled by 1, x^2 or y^2 when the retained daughter changes.
    T rho(const E4&tri,int p,T mx,T v)const{
        T parent=tri[p]*sq(v);
        mx=std::max(mx,parent);
        auto G=[&](T a){return a>0?gate(mx/a):0;};
        T num=p==3?G(parent):(G(tri[3]*x*x)+G(tri[3]*y*y))/2;
        if(!num)return 0;
        T den=G(parent);
        for(int i=0;i<4;i++)if(i!=p)den+=G(tri[i]*x*x)+G(tri[i]*y*y);
        return num/den;
    }
    Split split(const E4&tri,int p)const{
        T mx=0;
        for(int i=0;i<4;i++)if(i!=p)mx=std::max(mx,tri[i]);
        mx*=y*y;
        T a=rho(tri,p,mx,1),b=rho(tri,p,mx,x),d=rho(tri,p,mx,y);
        Split z{};
        if(!a&&!b&&!d)return z;
        z.active=true;
        T ly=std::log1p(-x),lx=std::log(x);
        T dy=d*std::exp(-cut*x/y);
        T diff=(a-d)-d*std::expm1(-cut*x/y);
        z.F=J(a,2*(lx+ly)*a);
        z.delta=J(diff,2*(lx+ly)*diff+4*ly*dy)*(1/X);
        z.bx=J(1,2*(ly-lx))*(b*std::exp(-cut*y/x)/X);
        z.by=J(dy,2*(lx-ly)*dy);
        z.hq=(z.delta-z.bx)+z.F*q0;
        z.hg=(z.delta-z.bx)+z.F*g0;
        return z;
    }
    Sum local(const E4&E,int omit,T obs)const{
        Sum out{};
        if(!wr||!obs||(!t&&(omit==1||omit==2)))return out;
        E4 tri{h/sq(E[0]),t/sq(E[1]),t*h/sq(E[2]),1/sq(E[3])};
        Split sp[4]{};
        for(int p:{0,1,3})sp[p]=split(tri,p);
        if(!sp[0].active&&!sp[1].active&&!sp[3].active)return out;
        Inv S{};T H=0;
        for(int i=0;i<4;i++)for(int j=0;j<i;j++){
            S[i][j]=S[j][i]=D[i][j]*E[i]*E[j];
            if(i!=omit&&j!=omit)H+=S[i][j];
        }
        T R=E[0]*E[1]*E[2]*E[3],H2=H*H;
        T common=obs*wr*sq(R)/(H*H2);
        T logpart=ln+std::log(sq(R)/H2/H2)-std::log(H);
        if(omit<0){
            J Gq[4]{},Aq[4]{},Gg[4]{},Ag[4]{},inter{};
            static constexpr int perm[6][4]={{0,1,2,3},{2,3,0,1},{0,2,1,3},{1,3,0,2},{0,3,1,2},{1,2,0,3}};
            for(auto&u:perm){
                int i=u[0],j=u[1],k=u[2],l=u[3];
                T a=S[i][j]/H,b=S[i][k]/H,d=S[i][l]/H,e=S[j][k]/H,f=S[j][l]/H,g=S[k][l]/H;
                if(!a)continue;
                T spin=k==0&&l==3?R*(t?2*c*std::sqrt(t)-t:2*c)/H2:b*f-d*e;
                T U[4]={},V[4]={};
                np5_gg(a,b,d,e,f,g,spin,t?0:E[0]*E[3]/H,U,V);
                for(int p:{i,j}){Gq[p]+=J(U[0],-U[1]);Aq[p]+=J(V[0],-V[1]);}
                for(int p:{k,l}){Gg[p]+=J(U[0],-U[1]);Ag[p]+=J(V[0],-V[1]);}
                if(t){
                    T I[4]={};
                    tree4(a,b,d,e,f,g,0,I);
                    tree4(a,e,f,b,d,g,0,I);
                    tree4(a,d,b,f,e,g,0,I);
                    tree4(a,f,e,d,b,g,0,I);
                    inter+=J(I[0],-I[1]);
                }
            }
            common*=4*(t?t:1)/(6*H);
            for(int p:{0,1,3}){
                auto&z=sp[p];
                out[p]={z.hq*(Gq[p]+inter),z.hq*(Aq[p]-inter*T(.5))+z.hg*Gg[p],z.hg*Ag[p]};
            }
        }else{
            int I[3],n=0;
            for(int i=0;i<4;i++)if(i!=omit)I[n++]=i;
            for(int m=0;m<3;m++){
                int g=I[m],a=I[(m+1)%3],b=I[(m+2)%3];
                T s=S[a][g],w=S[b][g],v=(2*S[a][b]*H+s*s+w*w)/(s*w);
                J tree(v/3,(v+sq(s+w)/(s*w))/3);
                for(int j=0;j<3;j++){
                    int k=I[(j+1)%3],h=I[(j+2)%3];
                    T u=S[k][omit],v=S[h][omit],d=S[k][h];
                    T rat=t?t*d/(u*v):u&&v?0:1/sq(E[omit]);
                    if(!rat)continue;
                    T D0=rat*std::exp(-cut*(u+v)/d);
                    for(int p:{0,1,3}){
                        auto&z=sp[p];if(!z.active)continue;
                        J q{},A{};
                        if(p==omit)A=-z.hg*D0;
                        else if(k!=p&&h!=p){
                            if(g==p)A=-z.hg*D0;else q=-z.hq*D0;
                        }else{
                            T alpha=cut*(k==p?u:v)/d,beta=cut*(k==p?v:u)/d;
                            // D_v-D_1 and D_{x/y}-D_x use expm1.
                            T dx=D0*std::expm1(-beta*y/x);
                            T dy=D0*std::expm1(-beta*x/y);
                            T ex=rat*std::exp(-alpha-beta*y/x);
                            T ey=rat*std::exp(-alpha-beta*x/y);
                            T mix=-ex*std::expm1(-beta);
                            if(g==p){
                                A=-(z.delta+z.F*g0)*((2*D0+dx+dy)/2)
                                    +z.by*((mix-dy)/(2*X))+z.bx*((D0+ey)/2);
                            }else{
                                q=-z.hq*D0-z.F*(qx*dx+qy*dy)*T(.5);
                                A=(z.delta+z.F*(q0-qx))*((dy-dx)/2)
                                    +z.by*((mix+dy)/(2*X))+z.bx*((ey-D0)/2);
                            }
                        }
                        T cf=m==j?2:0,ca=m==j?-1:1;
                        out[p][0]+=tree*q*cf;
                        out[p][1]+=tree*(q*ca+A*cf);
                        out[p][2]+=tree*A*ca;
                    }
                }
            }
        }
        for(int p:{0,1,3}){
            T L=logpart+2*std::log(E[p]);
            T w=common*(p==1?12:p==0?6:3);
            for(auto&v:out[p])v=v.logmul(L)*w;
        }
        return out;
    }
    Sum fixed(T z,T r,T u,T ub,int orient)const{
        Sum out{};
        if(!wr)return out;
        for(int i=0;i<4;i++)for(int j=0;j<i;j++){
            int a=orient?i:j,b=orient?j:i;
            T g=D[i][j];if(!g)continue;
            for(int k=0;k<4;k++)if(k!=i&&k!=j){
                int l=6-i-j-k;
                for(int m:{-1,k,l}){
                    if(!t&&(m==1||m==2))continue;
                    T U=(m==k?0:D[a][k])+(m==l?0:r*D[a][l]);
                    T V=(m==k?0:D[b][k])+(m==l?0:r*D[b][l]);
                    if(!U||!V)continue;
                    T d=1-z,C=m<0?z-g*r*D[k][l]/(U*V):z;
                    if(C<=0)continue;
                    E4 E{};E[k]=1;E[l]=r;
                    E[b]=u*U*C/(d*g);E[a]=ub*V*C/(g*(d+u*C));
                    axpy(out,local(E,m,C/(2*d*z*z*(d+u*C))),1);
                }
            }
        }
        return out;
    }
};
}
using namespace np5;
API void np5_unit(int n,double target,double*args,int orient,double*out){
    for(int a=0;a<n;a++){
        T x=*args++,r=*args++,u=*args++,ub=*args++,q=*args++,v=*args++;
        T t=2*q*q,c=std::cos(pi*v),s=sq(std::sin(pi*v)),L=std::log(t),B=std::log(T(2));
        auto R=Face(t,c,x,s).fixed(target,r,u,ub,orient);
        auto A=Face(0,c,x,s).fixed(target,r,u,ub,orient);
        for(int p:{0,1,3})for(int k=0;k<3;k++){
            T m=p==1?1:2;
            J Y=(R[p][k]-A[p][k]).logmul(m*L)*(2/q)+A[p][k].logmul(m*B/2)*B;
            *out++=Y.v;*out++=Y.d;*out++=A[p][k].v;*out++=A[p][k].d;
        }
    }
}
API void np5_check(double*en,double t,double c,double x,int m,double*out){
    E4 E{en[0],en[1],en[2],en[3]};
    auto q=Face(t,c,x,1-T(c)*c).local(E,m,1);
    for(int p:{0,1,3})for(auto v:q[p]){*out++=v.v;*out++=v.d;}
}
