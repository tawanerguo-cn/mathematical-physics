// All-pair dispersive calculation. No literature angular values used.
// Build: g++ -std=c++17 -O3 src/bubbles.cpp -o build/bubbles
#include <cmath>
#include <vector>
#include <cstdio>
#include <cstdlib>
#include <algorithm>
#include <stdexcept>
using R=long double;
const R pi=acosl(-1.L), b=2.L/3, c=5.L/3;
struct Moments {
    R res=0,fin=0,der=0;
    void contact(R weight,R logscale) {
        res+=weight; fin+=weight*logscale; der+=weight*logscale*logscale/2;
    }
    void cut(R weight,R logmass) {fin+=weight;der+=weight*logmass;}
    R B()const{return b*(fin-c*res);}
    R C()const{return b*b*(2*der-2*c*fin+(c*c-pi*pi/3)*res);}
};
struct Node{R x,w;};
std::vector<Node> gl(int n) {
    std::vector<Node> v;
    for(int i=0;i<n;i++){
        R q=cosl(pi*(i+.75L)/(n+.5L)), dp=0;
        for(int it=0;it<40;it++){
            R p=1,t=0;
            for(int j=1;j<=n;j++) {R f=((2*j-1)*q*p-(j-1)*t)/j;t=p;p=f;}
            dp=n*(q*p-t)/(q*q-1);
            R step=p/dp;q-=step;if(fabsl(step)<2.e-19L)break;
        }
        v.push_back({(1+q)/2,1/((1-q*q)*dp*dp)});
    }
    return v;
}
std::vector<Node> both(const std::vector<Node>& g,int m) {
    std::vector<Node> v;
    for(auto a:g){
        R u=powl(a.x,m)*.5L,w=a.w*m*u/a.x;
        v.push_back({u,w});v.push_back({1-u,w});
    }
    return v;
}
R F(R A,R B,R S,R u){return (A*B-u)*(1/(A*A)+1/(B*B))+2*(1+u)*S/(A*B);}
R SS(R t,R y,R z,R u,R S) {
    R K=t+y,d=t-y,V=d*d+4*t*y*(1-z),v=sqrtl(V),w=d*d/V;
    R J=2*logl((K+v)/(2*sqrtl(u)))/v;
    R h=u*(K-2)/V,k=(K-2*u)/V;
    R a=(d*h)*(d*h)-2*S*u*u*(1-w)/V;
    R f=2*d*d*h*k+2*S*u*(1-w)*K/V;
    R g=(d*k)*(d*k)-2*S*u*(1-w)/V;
    return .75L*(2*K*J-4+2/K*((2*(2+u)*S+d*d)*J+2*(1/u-1)*((d*d*h-a)*J+(d*d*k-f)-g*K/2))
                    -2/u*(a/u+f*J+g));
}
R PS(R A,R U,R V,R r,R y,R la){
    R u=A*r*la, P=2*r*U+u, Q=r*(2-la),Y=A*(Q-1);
    R W=V+y, m=U*(1-la)+la*W;
    R f2=4*U*V*(1-r)*la*(1-la);
    R delta=(U*(1-la)-W*la)*(U*(1-la)-W*la)+4*U*(y+V*r)*la*(1-la);
    R D=sqrtl(delta),J=1/D,I=m*J/delta;
    R d=r*la*(A+U-(2-la)*(W-U));
    R diff=((d*d+Q*Q*f2)*m+2*d*Q*f2)*J/delta-Q*Q*f2/((m+D)*D);
    R X2J=P*P*J-2*P+m;
    return .75L*(A*J+m/A-u*(1/(A*A)+I)+(2*(2+u)*((1-A+u)*J-1)+X2J+Y*Y*J)/A-diff/u);
}
struct Total {Moments pp,ps,ss;};
Total calc(R z,int n) {
    if(!(z>0 && z<1 && n>=3))throw std::invalid_argument("require 0<z<1, n>=3");
    const auto g=gl(n), outer=both(g,3);
    Total out;
    for(auto [t,wt]:outer) {
        R A=1-t,L=1-z*t,U=A*z*t/L,V=(1-z)*t/L;
        R J=wt*t*t*A*A/(2*L*L*L);
        R F0=F(A,V,U,0),T0=F(A,U,V,0);
        out.pp.contact(J*F0,logl(A));
        for(auto [x,w]:g) {
            R la=x*x*x*x, r=1-la, u=A*la;
            R F1=F(A,V+A*la/L,U*r,u);
            out.pp.cut(J*4*w/x*(r*r*F1-F0),logl(u));
            r=la;u=U*r;
            R y=A*r/L,wr=4*w*r/x;
            out.ss.cut(J*wr*r*A/U*SS(t,y,z,u,A*(1-r)),logl(u));
            R G0=1.5L*(r*r+(1-r)*(1-r))*T0, J1=4*J*wr*r;
            out.ps.contact(J1*G0,logl(A*r));
            R p=U/(U+V+y);
            for(auto [j,wj]:g) {
                // split at closest approach of the azimuthal pole
                R l=j*j*j, l1=1-j;
                R a=p*l*(10-15*j+6*j*j);
                R b1=p+(1-p)*l;
                R val1=PS(A,U,V,r,y,a)-G0;
                R val2=PS(A,U,V,r,y,b1)-G0;
                out.ps.cut(J1*wj*val1*30*p*j*j*l1*l1/a,logl(A*r*a));
                out.ps.cut(J1*wj*val2*3*(1-p)*j*j/b1,logl(A*r*b1));
            }
        }
    }
    return out;
}
#ifndef BUBBLES_LIB
int main(int argc,char**argv){
    int n=argc>1?atoi(argv[1]):30;
    R z;
    puts("z,A_pp,A_ps,B_pp,B_ps,B_ss,C_pp,C_ps,C_ss,Bf,Cff");
    while(scanf("%Lf",&z)==1){
        auto [p,m,s]=calc(z,n);
        printf("%.16Lg,%.16Lg,%.16Lg,%.16Lg,%.16Lg,%.16Lg,%.16Lg,%.16Lg,%.16Lg,%.16Lg,%.16Lg\n",
            z,p.res,m.res,p.B(),m.B(),s.B(),p.C(),m.C(),s.C(),p.B()+m.B()+s.B(),p.C()+m.C()+s.C());fflush(stdout);
    }
}
#endif
