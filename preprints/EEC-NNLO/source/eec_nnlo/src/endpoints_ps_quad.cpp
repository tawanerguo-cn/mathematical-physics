// PS phase-space integral after lambda IBP. Variables G=w+x*(1-w), 0<w<G<1.
// Build with -lquadmath for IEEE binary128 or -DPS_LONG for long double.
#include <vector>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>
#ifndef PS_LONG
#include <quadmath.h>
using R=__float128;
R L(R t) {return logq(t);}
R L1(R t) {return log1pq(t);}
R absval(R t) {return fabsq(t);}
R cs(R t) {return cosq(t);}
R convert(const char *s){return strtoflt128(s,nullptr);}
void fmt(char *s,R t){quadmath_snprintf(s,96,"%.33Qg",t);}
constexpr int terms=116;
const R eps=0x1p-109L;
const R pi=acosq(-1);
#else
using R=long double;
R L(R t){return logl(t);}
R L1(R t){return log1pl(t);}
R absval(R t){return fabsl(t);}
R cs(R t){return cosl(t);}
R convert(const char *s){return strtold(s,nullptr);}
void fmt(char *s,R t){snprintf(s,96,"%.19Lg",t);}
constexpr int terms=68;
const R eps=0x1p-61L;
const R pi=acosl(-1);
#endif
R square(R x){return x*x;}
const R zeta2=pi*pi/6;
R table[terms+1];
void init(){for(int i=1;i<=terms;++i)table[i]=R(1)/(i*i);}
R series(R x) { // Li_2(x), 0<=x<=1/2
    R p=table[terms];
    for(int i=terms-1;i>0;--i) p=p*x+table[i];
    return p*x;
}
R Li(R x,R xc){return x<=xc?series(x):zeta2-L(xc)*L1(-xc)-series(xc);}
R LiNeg(R x){return -Li(x/(1+x),1/(1+x))-square(L1(x))/2;}
struct Node{R x,y,w;}; // y=1-x kept away from cancellation
std::vector<Node> nodes(int n,int power) {
    std::vector<Node> out;
    if(n<3 || power<1 || power>10)throw std::invalid_argument("n>=3, 1<=power<=10 required");
    for(int i=0;i<n;i++){
        R t=cs(pi*(i+.75L)/(n+.5L)),dp=0;
        for(int j=0;j<=40;j++){
            R p=1,q=0;
            for(int k=1;k<=n;k++){R s=q;q=p;p=((2*k-1)*t*q-(k-1)*s)/k;}
            dp=n*(t*p-q)/(t*t-1);
            R delta=p/dp;
            if(absval(delta)<eps || t-delta==t)break;
            if(j==40) throw std::runtime_error("Legendre root");
            t-=delta;
        }
        R d=(t+1)/2,x=R(1)/2;
        for(int j=0;j<power;++j)x*=d;
        R weight=power*x/(d*(1-t*t)*dp*dp);
        out.push_back({x,1-x,weight});
        out.push_back({1-x,x,weight});
    }
    return out;
}
struct sums {
    R a=0,b=0,c=0;
    void add(const sums &s,R w){a+=s.a*w;b+=s.b*w;c+=s.c*w;}
};
sums density(R z,R y,R w,R wm,R x,R xm) {
    R G=w+wm*x, D=y+z*wm*xm, T=y+z*wm, P=y+z*wm*wm;
    R t=xm*wm/D,A=y*G/D,U=z*t*G;
    R a=xm*T/D,b=z*t*w,v=xm*P/D;
    R r=a*w/G,K=a+b,H=v*v,W=K-U;
    // X, Y, 1-X, 1-Y, X-Y are computed from positive polynomials.
    R X=P/T, Y=x*wm/G, Xc=z*w*wm/T, Yc=w/G;
    R lx=L(Xc),ly=L(Yc),l=lx-ly;
    R Rxy=y+z*wm*wm*xm;
    R F=-lx*L(w*Rxy/(G*P))+LiNeg(z*x*wm*wm/Rxy)-LiNeg(x*wm*T/(w*Rxy));
    R d=Li(X,Xc);
    R k0=l-ly,k1=l*l/2+d-2*Li(Y,Yc)-l*ly-ly*ly/2+lx*ly+F;
    R j0=-lx,j1=-l*lx-d+F+lx*lx/2;
    R J=K*U+2*K*r-2*U*U-5*U*r;
    R C0=(4*(-2*K*r+U*U*r*r+U*r+2*r*r+1)-4*A+2*A*A*(2*r*r-2*r+1))/(A*U);
    R C1=(-2*H*(H-10*K*r+8*U*r+12*r*r)+2*A*H*(-K+4*r)-A*A*(H+4*U*U*r*r))/(A*H*U);
    R C2=(4*H*r*(-K+2*r)+4*A*A*U*U*r*r)/(A*H*U);
    R B0=(4*r*(U*r+1)-4*A*r*r*(H-K*U+2*U*r)/H)/v;
    R B1=(2*H*H*(K-2*r+A)+A*A*(H*K+4*U*U*r*r*(K-2*r)))/(A*H*U*v);
    R D0=(2*H*(J-H)-2*A*H*(K+2*U*r)+A*A*(-H+4*U*r*r*W))/(A*H*U);
    R D1=(-2*H*J+4*A*H*U*r-4*A*A*U*r*r*W)/(A*H*U);
    R g=2*(r*r+square(1-r))*(U/A+A/U+2*xm*wm/(A*U));
    R h=D0+C0*k0+C1+B0*j0,k=D1+C0*k1+C1*k0+C2+B0*j1+B1*j0;
    R jac=3*t*t*w*a*xm*P/(2*D*D), l0=L(A*r)-R(5)/3;
    return {jac*g,jac*2/3*(h+l0*g),jac*4/9*(2*k+2*l0*h+(l0*l0-2*zeta2)*g)};
}
int main(int argc,char **argv) {
    int n=argc>1?atoi(argv[1]):28,m=argc>2?atoi(argv[2]):4;
    init();
    auto nodeset=nodes(n,m);
    puts("z,A_ps,B_ps,C_ps");
    char buf[256],a[96],b[96],c[96];
    while(scanf("%255s",buf)==1){
        R z=convert(buf);
        // Optional extra column encoded as z,y for precision near 1.
        const char *p=buf;
        while(*p && *p!=',')++p;
        R y=*p?convert(p+1):1-z;
        if(z<=0 || z>1 || y<=0 || y>1 || absval(z+y-1)>32*eps)throw std::invalid_argument("require 0<z<1");
        sums ans;
        for(auto w:nodeset){
            sums line;
            for(auto x:nodeset){
                // Split and blow up G=0 at w=x=0. Exact on both triangles.
                R xy=x.x*w.x, xc=x.y+x.x*w.y;
                line.add(density(z,y,w.x,w.y,xy,xc),x.w*w.x);
                line.add(density(z,y,xy,xc,w.x,w.y),x.w*w.x);
            }
            ans.add(line,w.w);
        }
        fmt(a,ans.a);fmt(b,ans.b);fmt(c,ans.c);
        printf("%.*s,%s,%s,%s\n",int(p-buf),buf,a,b,c);
        fflush(stdout);
    }
}
