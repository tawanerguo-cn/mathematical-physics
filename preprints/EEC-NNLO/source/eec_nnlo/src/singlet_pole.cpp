#include <cmath>
#include <vector>
#include <cstdio>
#include <cstdlib>
#include <algorithm>
#include <stdexcept>
using R=long double;
const R pi=acosl(-1.L);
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
// Integrate the simple soft pole over phi analytically, before any quadrature.
struct Harm {
    R peak,diff,k,base;
    Harm(R x,R y):peak(std::max(x,y)),diff(fabsl(x-y)),k(sqrtl(std::min(x,y)/peak)),base(x+y){}
};
R num(R a,R b,R c,R d,R e,R f) {
    return (a+b+e+f)*(a*f-b*e-c*d)-2*b*(a+d)*(f+c)+2*e*c*d;
}
struct Poly {
    R a,b,c,d,e,f;
    bool cross;
    R u1,u2,u3,u4;
    Poly(R a,R b,R c,R d,R e,R f,bool cr):a(a),b(b),c(c),d(d),e(e),f(f),cross(cr){
        u1=1/((b+c+f)*(a+b+d));u2=1/((d+e+f)*(a+b+d));
        u3=1/((b+c+f)*(a+c+e));u4=1/((d+e+f)*(a+c+e));
    }
    R operator()(R h)const {
        R A=cross?a-h:a,F=cross?f-h:f,B=cross?b:b-h,E=cross?e:e-h,C=c+h,D=d+h;
        return num(A,B,C,D,E,F)*u1-num(A,D,E,B,C,F)*u2-num(A,C,B,E,D,F)*u3+num(A,E,D,C,B,F)*u4;
    }
};
R average(R x,R y,R A,R B,R t,R r,bool cr) {
    R tr=t*r,vr=(1-t)*(1-r),dr=t*(1-r),qr=(1-t)*r;
    Harm a(A*tr,B*vr),f(A*vr,B*tr),c(A*dr,B*qr),d(A*qr,B*dr);
    R h=2*sqrtl(A*B*tr*vr);
    if(!cr){
        Poly p(x,a.base,c.base,d.base,f.base,y,false);
        R l0=logl((a.peak*f.peak)/(c.peak*d.peak));
        R l1=-(a.k+f.k+c.k+d.k);
        R l2=-(a.k*a.k+f.k*f.k-c.k*c.k-d.k*d.k)/2;
        R l3=-(a.k*a.k*a.k+f.k*f.k*f.k+c.k*c.k*c.k+d.k*d.k*d.k)/3;
        R m=p(0),up=p(h),um=p(-h),v=(up-um)/2;
        R p2=(up+um)/2-m,p3=4*(v-p(h/2)+p(-h/2))/3;
        return (m*l0+(v-p3)*l1+p2*(l0+l2)/2+p3*(3*l1+l3)/4)/(x*y);
    }
    Poly p(a.base,x,c.base,d.base,y,f.base,true);
    R L=logl((x*y)/(c.peak*d.peak));
    R h1=-h*(c.k+d.k);
    auto residue=[&](Harm line){
        return p(line.base)/line.diff*(L-2*log1pl(line.k*(c.k+d.k+line.k*c.k*d.k)));
    };
    R j=p(1),k=p(-1),p2=(j+k)/2-p(0),p3=2*(j-k-2*(p(.5L)-p(-.5L)))/3;
    return (residue(a)-residue(f))/(f.base-a.base)+(p2+(a.base+f.base)*p3)*L+p3*h1;
}
R angle(R z,int n,bool cr,bool inclusive) {
    auto fine=gl(n),full=both(fine,2);
    R out=0;
    #pragma omp parallel for reduction(+:out) schedule(dynamic)
    for(int i=0;i<(int)full.size();i++){
        R a=full[i].x;
        for(auto tn:full){
            R t=tn.x;
            R J=z*t*(1-t)/(1-z),v0=2*J/(1+2*J+sqrtl(1+4*J));
            auto kernel=[&](R v){
                R b=a*v,x=a*b,y=(1-a)*(1-b),A=a*(1-b),B=b*(1-a);
                R m=B*(1-t)/(A*t+B*(1-t)),j=B*t/(A*(1-t)+B*t);
                R q[]={0,m,1-j,j,1-m,1-t,1};
                std::sort(q,q+7);
                R sum=0;
                for(int k=0;k<6;k++){
                    R h=q[k+1]-q[k]; if(h<1e-16L)continue;
                    for(auto rn:full){
                        R r=q[k]+h*rn.x;
                        sum+=h*rn.w*average(x,y,A,B,t,r,cr);
                    }
                }
                R measure=a*(a-b)*(a-b)/16;
                R wt=inclusive?1:(cr?2:1)*x/z*v*(1-v)/((1+v)*z*(1-z));
                return sum*measure*wt;
            };
            R sum=0;
            if(inclusive){for(auto vn:full)sum+=vn.w*kernel(vn.x);}
            else sum=kernel(v0);
            out+=sum*tn.w*full[i].w;
        }
    }
    return out;
}
int main(int argc,char**argv){
    int n=argc>1?atoi(argv[1]):8;
    if(argc==3 && std::atoi(argv[2])==1){
        R j=angle(.5L,n,false,true),k=angle(.5L,n,true,true);
        R ref=7.L/3-pi*pi/9-pi*pi*pi*pi/135-1.2020569031595942854L/2;
        printf("%d,%.15Lg,%.15Lg,%.15Lg,%.5Lg,%.5Lg\n",n,j,k,ref,j-ref,k-ref);
        return 0;
    }
    R z;
    puts("z,same_line,cross_line,RR_single_pole,RV_single_pole");
    while(scanf("%Lf",&z)==1){
        R j=angle(z,n,false,false),k=angle(z,n,true,false);
        printf("%.12Lg,%.15Lg,%.15Lg,%.15Lg,%.15Lg\n",z,j,k,j+k,-j-k);
        fflush(stdout);
    }
}
