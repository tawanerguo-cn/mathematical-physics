// Independent first C-parameter moment. See derivations/moments.md.
// Uses no angular EEC evaluator and no NLO shape function.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>
using R=long double;
const R pi=acosl(-1.L);
inline R sq(R x){return x*x;}
struct Node{R x,wt;};
std::vector<Node> gl(int n) {
    std::vector<Node> g;
    for(int i=0;i<n;i++){
        R x=cosl(pi*(i+.75L)/(n+.5L)),d;
        for(int j=0;j<32;j++){
            R p=1,v=0;
            for(int k=1;k<=n;k++){R old=p;p=((2*k-1)*x*p-(k-1)*v)/k;v=old;}
            d=n*(x*p-v)/(x*x-1);
            R dx=p/d;x-=dx;if(fabsl(dx)<2e-19L)break;
        }
        g.push_back({(1+x)/2,1/((1-x*x)*d*d)});
    }
    return g;
}
std::vector<Node> edge(int n,int p,bool split=true){
    std::vector<Node> out;
    for(auto [x,w]:gl(n)){
        R y=powl(x,p)/(split?2:1);
        out.push_back({y,p*y*w/x});
        if(split)out.push_back({1-y,p*y*w/x});
    }
    return out;
}
// I_j = <v^(2j)/(K^2-D^2*v^2)> multiplied by w^2.
inline std::array<R,3> Ivec(R r) {
    R K=1+r,D=1-r;
    if(D>.25L*K){
        R i=-logl(r)/(2*K*D),j=(sq(K)*i-1)/sq(D);
        return {i,j,(sq(K)*j-1.L/3)/sq(D)};
    }
    R x=sq(D/K),a=0,b=0,c=0;
    for(int k=18;k>=0;k--){
        a=1.L/(2*k+1)+x*a;
        b=1.L/(2*k+3)+x*b;
        c=1.L/(2*k+5)+x*c;
    }
    return {a/sq(K),b/sq(K),c/sq(K)};
}
struct Values { R h,F,J; };
Values integrand(R w,R r,R t,std::array<R,3> Iv,int check=0) {
    R u=r*w*w, D=w*(1-r),K=w*(1+r),A=w*(t+(1-t)*r),B=w*(1-t+t*r),
      x=(1-w)+(1-t)*D,y=(1-w)+t*D, S=(1-w)*(1-r*w), M=t*(1-t)*D*D,ab=A*B;
    R F=M*(1/sq(A)+1/sq(B))+2*(1+u)*S/ab;
    R q=1-2*t, dh=u*q*(2-K),alpha=(D*B+dh)/K,a2=(D*A-dh)/K;
    R beta2=4*S*u*t*(1-t), d=(dh+u*D)/K, e=(-dh+u*D)/K;
    R P=u+S*M/(x*y)+(B-u)*(A*(1-K)+u)/(x*K)+(A-u)*(B*(1-K)+u)/(y*K);
    R g0=F+2*S/ab;
    R gt=beta2*(2/ab-sq(K/ab)/u);
    R gv=F-6*S/ab-gt; // avoids loss of precision near an edge
    R gmix=2*((alpha-a2)/ab-K*q*(2-K)/sq(ab)); // multiply by beta
    R Q0=4*sq(u),Qv=K*(d*d/x+e*e/y),Qt=K*beta2*(1/x+1/y),Qmix=2*K*(d/x-e/y);
    auto [i,j,k]=Iv;
    R ans=g0*(Q0*i+Qv*j+Qt*(i-j)/2)+gv*(Q0*j+Qv*k+Qt*(j-k)/2)
        +gt*(Q0*(i-j)/2+Qv*(j-k)/2+3*Qt*(i-2*j+k)/8)+beta2*gmix*Qmix*(j-k)/2;
    R value=3*(P*F-.75L*ans/sq(w));
    if(check){
        // Distinct evaluation with literal pair weights and an angular sum.
        R direct=0,avg=0;
        for(auto [h,vw]:gl(120)){
            R v=2*h-1;
            for(int j=0;j<12;j++) {
                R tq=sqrtl(beta2*(1-v*v))*cosl(2*pi*j/12),X=alpha*v+tq,Y=a2*v-tq;
                R c=(K+D*v)/2,d2=K-c;
                R ac=(B-u+X)/2,ad=(B-u-X)/2,bc=(A-u+Y)/2,bd=(A-u-Y)/2;
                R G=.75L*(g0+(X*X+Y*Y)/ab-sq((A*X-B*Y)/ab)/u);
                R obs=3*(1-S*S/(x*y)-sq(ac)/(x*c)-sq(ad)/(x*d2)-sq(bc)/(y*c)-sq(bd)/(y*d2)-u*u/(c*d2));
                direct+=G*obs*vw/12;avg+=G*vw/12;
            }
        }
        R gv_direct=(sq(alpha)+sq(a2))/ab-u*sq(q*(2-K)/ab);
        return {direct/value-1, avg/F-1, .75L*(g0+(gv_direct+gt)/3)/F-1};
    }
    return {w*sq(1-r)*value,F,.75L*(g0+(gv+gt)/3)};
}
int main(int argc,char** argv){
    int n=argc>1?atoi(argv[1]):24,p=argc>2?atoi(argv[2]):3;
    if(n==0){
        puts("w,r,t,rel_obs,rel_G,rel_G_tensor");
        for(R w:{.03L,.4L,.987L})for(R r:{.031L,.4L,.78L,.999L})for(R t:{.03L,.53L,.9L}){
            auto [a,b,c]=integrand(w,r,t,Ivec(r),1);
            printf("%.5Lg,%.5Lg,%.5Lg,%.7Lg,%.7Lg,%.7Lg\n",w,r,t,a,b,c);
        }
        return 0;
    }
    // Symmetry in t<->1-t. Smooth both ends of w, and t=0 and r=0.
    const auto ws=edge(n,p),ts=edge(n,p,false),rs=edge(n,p,false);
    R A=0,B=0,C=0,delta=0,b=2.L/3,ct=5.L/3;
    std::vector<std::array<R,3>> Itab;
    for(auto [r,wt]:rs)Itab.push_back(Ivec(r));
    for(auto [w,ww]:ws)for(auto [t0,tw]:ts){
        R t=t0/2,x=1-w*t,y=(1-w)+w*t,h0=6*(1-w)*(x*x+y*y)/(x*y),lw=2*logl(w);
        R f=lw*h0,der=lw*lw*h0/2;
        int i=0;
        for(auto [r,rw]:rs){
            auto [h,F,J]=integrand(w,r,t,Itab[i++]);
            R cut=(h-h0)*rw/r;
            f+=cut;der+=cut*(lw+logl(r));delta=std::max(delta,fabsl(J/F-1));
        }
        R wt=ww*tw;
        A+=wt*h0;B+=wt*b*(f-ct*h0);C+=wt*b*b*(2*der-2*ct*f+(ct*ct-pi*pi/3)*h0);
    }
    printf("%d,%d,%.17Lg,%.17Lg,%.17Lg,%.6Lg\n",n,p,A,B,C,delta);
}
