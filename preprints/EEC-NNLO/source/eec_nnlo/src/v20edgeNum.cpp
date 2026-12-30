// Independent tensor product of Gauss-Legendre functionals, one thread.
// The companion Python driver supplies all nodes and endpoint maps.
#include <cmath>
#include <iostream>
#include <iomanip>
#include <vector>

#ifdef EXTENDED
using Real=long double;
#else
using Real=double;
#endif

struct Node {Real x, w;};
struct Sum {
    Real sum=0., err=0.;
    void add(Real y) {
        y -= err;
        const Real s = sum + y;
        err = (s-sum)-y;
        sum = s;
    }
};

// -Li2(1-exp(t)) for 0<=t<=log(2). Bernoulli series through B_22.
static inline Real minus_li(Real t) {
    const Real h=t*t;
    Real p=2.39521862102618674574028e-19L;
    p=-1.03565176121812470144834e-17L+h*p;
    p=4.51898002961991819165048e-16L+h*p;
    p=-1.99392958607210756872364e-14L+h*p;
    p=8.92169102045645255521799e-13L+h*p;
    p=-4.06476164514422552680591e-11L+h*p;
    p=1.89788699889709990720092e-9L+h*p;
    p=-9.18577307466196355085244e-8L+h*p;
    p=1.L/211680.L+h*p;
    p=-1.L/3600.L+h*p;
    p=1.L/36.L+h*p;
    return t*(1.+t/4.+h*p);
}
static inline Real G(Real r){
    if(r==0.)return -4.;
    const Real t=std::log1p(r);
    if(r<=1.)return 2.-3.*((1.+r)*t+minus_li(t))/r;
    const Real b=std::log1p(1./r), c=t-b;
    return 2.-3.*((1.+r)*t+1.644934066848226436472415L+c*c*.5-minus_li(b))/r;
}

static inline Real sq(Real t){return t*t;}
static inline Real pow4(Real t){return sq(t*t);}

static Sum integral(const std::vector<Node> *g,int alt){
    Sum H;
    for(const auto a:g[0])for(const auto b:g[1]){
        const Real alpha=a.x, beta=b.x;
        const Real L=alpha*beta, A=1.-alpha, B=1.-beta;
        const Real h=A+alpha*B;
        const Real abw=a.w*b.w;
        for(const auto t:g[2])for(const auto y:g[3]){
            const Real T=t.x,V=y.x;
            Real weight=abw*t.w*y.w;
            Sum row;
            if(alt==0){
                const Real D=h+L*(1.-T)*(1.-V);
                const Real base=alpha*V/A;
                weight*=h*sq(A*V)*(1.-V)*(1.-T)/pow4(D);
                for(const auto e:g[4]){
                    const Real v=e.x, f=A*beta*(1.-v);
                    const Real p=B+f, u=B+f*T;
                    const Real W=1.-L*T*(1.-v), J=1.-T+T*V*v;
                    const Real factor=u*u/(p*W);
                    row.add(e.w*factor*G(base*v*factor/J));
                }
            }else{
                // Back in x=1 gauge. r and y use B_orig=1+s, independently of A_orig.
                const Real s=alpha/A, Ap=1./B, Bp=1.+s, X=Ap+s;
                const Real r=Bp*T/(1.-T), yp=(Bp+r)*V/(1.-V);
                const Real K=Ap*(1.+r)+s, P=K+Ap*yp, S=Bp+r+yp;
                const Real jac=Bp*(Bp+r)/sq(A*B*(1.-T)*(1.-V));
                weight*=jac*yp/(s*pow4(S)*K*K*Bp);
                const Real c=yp*r*Ap*Ap/(P*X), q=yp*s*K/(P*X);
                const Real d0=X*(Bp+r)/(Bp*K),d1=X/Bp,dm=X*(Bp+r*Ap)/(Bp*K);
                for(const auto e:g[4]){
                    const Real v=e.x,u=1.-v;
                    const Real fac=q*sq(dm*u+v)/((d0*u+v)*(d1*u+v));
                    row.add(e.w*fac*G(v*fac/(1.+c*v)));
                }
            }
            H.add(weight*row.sum);
        }
    }
    return H;
}

int main(){
    std::cout<<std::setprecision(24);
    int mode;
    while(std::cin>>mode){
        if(mode==2){
            Real x;
            std::cin>>x; std::cout<<G(x)<<"\n";
            continue;
        }
        std::vector<Node> g[5];
        for(auto &r:g){
            int n;
            std::cin>>n;r.resize(n);
            for(auto &p:r)std::cin>>p.x>>p.w;
        }
        std::cout<<integral(g,mode).sum<<"\n"<<std::flush;
    }
}
