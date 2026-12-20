// Angular average of the identical-flavor tree interference times a renormalized quark bubble.
// Build with: c++ -O3 -std=c++17 src/exch.cpp -o build/exch
#include <cmath>
#include <array>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <stdexcept>
using R=long double;
const R pi=acosl(-1.L);
struct Result {R b[4]={},l[4]={};};
struct Point {R x,y,w;};
std::vector<Point> gauss(int n) {
    std::vector<Point> out;
    for(int i=0;i<n;i++){
        R q=cosl(pi*(i+.75L)/(n+.5L)), dp=0;
        for(int it=0;it<40;it++) {
            R a=1,b=0;
            for(int j=1;j<=n;j++){R c=((2*j-1)*q*a-(j-1)*b)/j;b=a;a=c;}
            dp=n*(q*a-b)/(q*q-1);
            R step=a/dp;q-=step;if(fabsl(step)<2.e-19L)break;
        }
        out.push_back({(1+q)/2,(1-q)/2,1/((1-q*q)*dp*dp)});
    }
    return out;
}
std::vector<Point> mapped(std::vector<Point> const&grid,int power) {
    std::vector<Point> out;
    for(auto p:grid){
        R x=powl(p.x,power)/2;
        R w=p.w*power*x/p.x;
        out.push_back({x,1-x,w});out.push_back({1-x,x,w});
    }
    return out;
}
static inline R poly(R a,R b,R c,R d,R h,R f){
    R t=a+b+d,u=b+c+f,v=d+h+f;
    R k=(a*f-c*d)*(a+c+d+f);
    R nt=k+b*h*(c-a-d-f),nu=-k+b*h*(a-c-d-f);
    R nv=2*h*(b*h-(a+c)*(d+f));
    return -(2*b*(a+d)*(c+f)*v*v+nt*u*v+nu*t*v+nv*t*u);
}
struct DCT {
    R c[5][5];
    DCT(){
        for(int j=0;j<5;j++){
            c[j][0]=1;
            c[j][1]=cosl(pi*(j+.5L)/5);
            for(int n=2;n<5;n++)c[j][n]=2*c[j][1]*c[j][n-1]-c[j][n-2];
        }
    }
};
const DCT dct;

struct Node {
    R g,A,B,m,Z,H;
    // averages of 1/(R+Y), 1/(P-Y), 1/(R+Y)^2 times a polynomial N.
    std::array<R,4> angle(R x,R y,int side) const {
        R r=A*x,p=A*y;
        R c=B*(H*x+Z*y),d=B*(Z*x+H*y);
        R h=2*B*sqrtl(Z*H*x*y);
        R R0=g+r,P0=g+p+B;
        R diff=B*(x-Z),diff2=B*(y-Z);
        R e=sqrtl(R0*(R0+2*c)+diff*diff),f=sqrtl((g+p)*(g+p+2*d)+diff2*diff2);
        R ar=R0+c, ap=g+p+d;
        R hr=-h/(ar+e),hp=h/(ap+f);
        R wt[3][5];
        R tr=1,tp=1;
        for(int i=0;i<5;i++){
            R a=tr/e,b=tp/f,w=i?0.4L:0.2L;
            wt[0][i]=w*a;
            wt[1][i]=w*(a+b)/(R0+P0);
            wt[2][i]=(wt[1][i]+w*a*(ar+i*e)/(e*e))/(R0+P0);
            tr*=hr;tp*=hp;
        }
        R v0=0,v1=0,v2=0;
        for(int j=0;j<5;j++){
            R y1=c+h*dct.c[j][1],y2=d-h*dct.c[j][1];
            R a=0,b=0,k=0;
            for(int i=0;i<5;i++){
                a+=dct.c[j][i]*wt[0][i];
                b+=dct.c[j][i]*wt[1][i];
                k+=dct.c[j][i]*wt[2][i];
            }
            v0+=poly(g,y1,y2,r,p,m)*a;
            v1+=poly(y2,g,y1,p,m,r)*b;
            v2+=poly(y2,p,m,g,y1,r)*k;
        }
        R s=A+m;
        v0/=2*r*m*(B+m)*s*s;
        v1/=2*p*r*s*s;
        v2/=2*g*r*s;

        // Pair 24. N(Y) is quadratic and N(0)=A B (x-Z) k.
        R k=(B*B*R0+2*B*g*(m+A)+2*g*m*m+2*g*m*p+g*(p-r)*A-2*m*r*A-r*A*A);
        R n0=A*B*(x-Z)*k;
        R n2=A*(-B*B-2*B*(g+m)-2*g*m+A*A);
        R n1=(poly(B-1,m,p,1,g,r)-poly(B+1,m,p,-1,g,r))/2;
        R v3=((A*k*side-n0/e)/(R0*R0)+(n1-n0/R0-R0*n2)*ar/(e*e*e)+n2/e)/(2*r*(B+m)*s);
        return {v0,v1,v2,v3};
    }
    void add(R x,R y,R wt,int side,Result&out) const {
        auto Q=angle(x,y,side);
        R r=A*x,p=A*y,lr=logl(r);
        R logs[]={lr+logl(m),lr+logl(p),lr+logl(g),2*lr};
        int mult[]={2,1,2,1};
        for(int k=0;k<4;k++){
            R v=-wt*mult[k]*Q[k];
            out.b[k]+=v;
            out.l[k]+=v*logs[k];
        }
    }
};
Result run(R z,int n,int power){
    if(!(z>0&&z<1&&n>=4&&power>=1))throw std::invalid_argument("bad arguments");
    const auto g=gauss(n),mt=mapped(g,power);
    Result res;
    for(auto [m,u,wm]:mt){
        R v=1-z+z*m;
        R Z=z*m/v,H=(1-z)/v;
        for(auto [t,tb,wt]:mt){
            R d=tb+v*t,x=u*t,y=u*tb/d,a=x*v/d,b=u*tb,qq=z*x*y;
            Node row{qq,a,b,m,Z,H};
            R c=wm*wt*u*x*x*y*y/(2*d);
            for(auto [h,s,w]:mt) {
                R W=c*w;
                row.add(Z*h,H+Z*s,W*Z,-1,res);
                row.add(Z+H*s,H*h,W*H,1,res);
            }
        }
    }
    return res;
}

#ifndef EXCH_LIBRARY
int main(int argc,char **argv){
    int n=argc>1?atoi(argv[1]):16;
    int power=argc>2?atoi(argv[2]):2;
    R z;
    while(scanf("%Lf",&z)==1){
        auto res=run(z,n,power);
        R b=0,l=0;
        for(auto x:res.b)b+=x;
        for(auto x:res.l)l+=x;
        printf("%.18Lg %.18Lg %.18Lg %.18Lg",z,b,l,(l-10*b/3)*2/3);
        for(auto x:res.b)printf(" %.18Lg",x);
        for(auto x:res.l)printf(" %.18Lg",x);
        printf("\n");fflush(stdout);
    }
}
#endif
