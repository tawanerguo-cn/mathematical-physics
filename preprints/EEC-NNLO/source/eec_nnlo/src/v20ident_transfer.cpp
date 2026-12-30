// Four-parton transfer moments.  The azimuthal measure is eliminated exactly.
// Reuse the Born trace and the constant-weight 24 row of the NLO calculation.
#define EXCH_LIBRARY
#include "exch.cpp"
#include <algorithm>
using std::array;
using Moments=array<R,4>; // 1, log d f, sum log s_ij, log bh
struct Fourier {
    R v[5],sq[5];
    Fourier(R d,R U,R p,R a,R ell) {
        // d=sqrt(U^2-V^2), p=-V/(U+d).
        // logarithm = ell-2*sum_{n>=1} a^n cos(n phi)/n
        R h=a*p,w=-log1pl(-h),x=ell-2*w,dx=-2*h/(1-h),ap=1;
        for(int n=0;n<5;n++) {
            if(n){
                ap*=a;
                if(fabsl(h)<.125L){
                    w=0;
                    for(int j=23;j>=0;j--)w=1.L/(n+j)+w*h;
                }else w=(w-(n>1?1.L/(n-1):0))/h;
                dx=p*(dx+x)+ap*(2*p*p*w-(1-p*p)*(1/(1-h)-n*w));
                x=p*x-(1-p*p)*ap*w;
            }
            v[n]=x/d;
            sq[n]=(U*v[n]+dx)/(d*d);
        }
    }
};
struct Chart:Node{
    Moments at(R x,R y,int side) const {
        R r=A*x,p=A*y,c=B*(H*x+Z*y),d=B*(Z*x+H*y);
        R h=2*B*sqrtl(Z*H*x*y);
        R U=g+r+c,V=g+p+d,sum=2*g+A+B;
        R e=B*fabsl(x-Z),f=B*fabsl(y-Z);
        R L=sqrtl((g+r)*(g+r+2*c)+e*e),M=sqrtl((g+p)*(g+p+2*d)+f*f);
        R l=-h/(L+U),q=h/(M+V);
        R a[3]={0,-h/(e+c),h/(f+d)};
        R ell[3]={1,logl((e+c)/2),logl((f+d)/2)};
        R coeff[3][5]{};
        for(int j=0;j<5;j++){
            R Y=c+h*dct.c[j][1],T=d-h*dct.c[j][1];
            R val[3]={poly(g,Y,T,r,p,m)/(2*r*m*(B+m)*(A+m)*(A+m)),
                      poly(T,g,Y,p,m,r)/(2*p*r*(A+m)*(A+m)),
                      poly(T,p,m,g,Y,r)/(2*g*r*(A+m))};
            for(int k=0;k<3;k++)for(int n=0;n<5;n++)
                coeff[k][n]+=val[k]*dct.c[j][n]*(n?.4L:.2L);
        }
        R J[3][3]{};
        for(int b=0;b<3;b++){
            Fourier F(L,U,l,a[b],ell[b]),G(M,V,q,a[b],ell[b]);
            for(int n=0;n<5;n++){
                R D=(F.v[n]+G.v[n])/sum;
                J[0][b]+=coeff[0][n]*F.v[n];
                J[1][b]+=coeff[1][n]*D;
                J[2][b]+=coeff[2][n]*(D+F.sq[n])/sum;
            }
        }
        R o=angle(x,y,side)[3];
        R plain=2*J[0][0]+J[1][0]+2*J[2][0];
        R both=0;
        for(int j:{1,2})both+=2*J[0][j]+J[1][j]+2*J[2][j];
        // In the 24 row the two integrated logs may each be exchanged
        // by the simultaneous relabelling of both antiquarks.
        R all=plain*logl(g*r*p*m)+both+o*logl(g*m*r*r*p*p);
        R same=2*(logl(p)*(J[0][0]+J[2][0])+J[0][1]+J[2][1])+logl(g*m)*(J[1][0]+o);
        R pair=2*J[0][0]*logl(r*m)+J[1][0]*logl(r*p)+2*J[2][0]*logl(r*g)+2*o*logl(r);
        return {plain+o,pair,all,same};
    }
};
Moments project(R z,int n,int power){
    const auto mt=mapped(gauss(n),power);
    Moments res{};
    for(auto [m,u,wm]:mt){
        R v=1-z+z*m,Z=z*m/v,H=(1-z)/v;
        for(auto [t,tb,wt]:mt){
            R d=tb+v*t,x=u*t,y=u*tb/d,a=x*v/d,b=u*tb,qq=z*x*y;
            Chart row{{qq,a,b,m,Z,H}};
            R c=wm*wt*u*x*x*y*y/d;
            // Split at both moving branch points so that the log moments
            // and the sign in the 24 row are smooth on each subinterval.
            R lo=std::min(Z,H),hi=std::max(Z,H);
            for(auto [h,s,w]:mt) {
                auto add=[&](R r,R p,R J,int side){
                    if(!J)return;
                    auto o=row.at(r,p,side);
                    for(int k=0;k<4;k++)res[k]+=c*w*J*o[k];
                };
                add(h*lo,hi+s*lo,lo,-1);
                add(lo+(hi-lo)*h,lo+(hi-lo)*s,hi-lo,Z<H?1:-1);
                add(hi+s*lo,h*lo,lo,1);
            }
        }
    }
    return res;
}
#ifdef _WIN32
#define API extern "C" __declspec(dllexport)
#else
#define API extern "C"
#endif
API void ident_transfer(double z,int n,int power,double*out){
    for(auto x:project(z,n,power))*out++=x;
}
API void ident_log(double z,double m,double t,double u,double*out){
    R D=1-z*(1-m)*t,v=1-z*(1-m),x=(1-m)*t,y=(1-m)*(1-t)/D;
    Chart a{{z*x*y,x*v/D,(1-m)*(1-t),m,z*m/v,(1-z)/v}};
    for(auto r:a.at(u,1-u,u<a.Z?-1:1))*out++=r;
}

