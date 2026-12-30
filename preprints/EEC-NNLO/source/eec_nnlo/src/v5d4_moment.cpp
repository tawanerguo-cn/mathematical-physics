// Direct EEC moment in (134) rest frame. No use of fixed-angle charts.
#include "v5d4.hpp"
bool fast=false;
using Vec=std::array<T,2>;
T loop3(T a,T b,T c,T Born){
 T V=(a/(a+b)+a/(a+c)+(a+c)/b+(a+b)/c)/2;
 auto piece=[&](T x,T y){
    return logl(x)*(x/(a+y)+(.5L*(4*a*a+2*a*x+4*a*y+x*y))/sq(a+y));
 };
 return V+piece(b,c)+piece(c,b)-Born*(rli(b,c)+5.L/3*logl(b*c));
}
T obs(T a,T b,T c,T d,T e,T f,int power){
 T x=a+b+c,y=a+d+e,t=b+d+f,v=c+e+f;
 auto weight=[&](T u,T h,T k){
    if(!u)return 0.L;
    T z=u/(h*k);
    return u*(1-z)*powl(2*z-1,power);
 };
 return weight(a,x,y)+weight(b,x,t)+weight(c,x,v)+weight(d,y,t)+weight(e,y,v)+weight(f,t,v);
}
Vec solve(int n,int az,int order,int power,T shift){
 auto G=grid(n,order);
 Vec sum={};
 std::vector<T> angles;
 for(int j=0;j<az;j++)angles.push_back(cosl(pi*(j+shift)/az));
 for(auto k:G)for(auto x:G){
   T U=k.x,A=k.y*x.x,C=k.y*x.y;
   T m=obs(A,U,0,C,0,0,power);
   T Born=(sq(U)+sq(C)+2*A)/(U*C),V=loop3(A,U,C,Born);
   for(auto t:G)for(auto r:G){
     T u=t.x*r.x,v=t.y,w=t.x*r.y;
     T b=u*U,c=v*U,f=w*U;
     T fac=k.w*x.w*t.w*r.w*U*k.y*t.x/4;
     T alpha=u+v;
     T a=A*alpha,d0=(A*v*w+C*u)/alpha,e0=(A*u*w+C*v)/alpha,h=2*sqrtl(A*C*u*v*w)/alpha;
     T coeff=(-7+2*logl(f))/3,p=SD(b,c,f);
     T E=((u*u+v*v)/w+u+v)/U;
     T ru=rli(u,w),rv=rli(v,w);
     T E31=-(ru+rv+1.5L*logl(u*v)+13.L/6*logl(w)-40.L/9)*E+(ru*u+rv*v)/U;
     T SA=2*coeff*p*Born*m;
     // In the folded B sector the two F^rho factors differ by (U/C)^rho.
     // Subtract their antisymmetric collinear residue and restore its finite part.
     T P=sq(t.x)+sq(t.y);
     T skew=P*(logl(t.x*t.y)+1.L/3)*logl(C/U)*Born/2;
     T endpoint=skew/f-11.L/36*Born*sq(logl(C/U))/(U*t.x);
#ifdef LEGACY5
     endpoint=0; // deliberately reproduce the unsubtracted failure
#endif
     T SB=(endpoint+E*V+((5.5L-11.L/6*logl(U))*E+E31-1/(3*f))*Born)*m;
     T KA=0,KB=0;
     for(auto co:angles){
       T d=d0-h*co,e=e0+h*co;
       T z4=obs(a,b,c,d,e,f,power);
       T G,M,H,G1,M1,H1;
       tree(a,b,c,d,e,f,b*e-c*d,G,M,H);
       KA+=2*coeff*G*p/(p+SD(e,d,f))*z4;
       if(fast)continue;
       tree(a,c,b,e,d,f,b*e-c*d,G1,M1,H1);
       T Q=(uc(a,b,c,d,e,f)+uc(a,d,e,b,c,f)+uc(a,c,b,e,d,f)+uc(a,e,d,c,b,f))/64;
       KB+=(Q+(H+H1)/2+M*(19.L/2+31.L/9-2.L/3*logl(f)-.75L*logl(b*c*d*e)))*z4;
     }
     sum[0]+=fac*(KA/az-SA);
     if(!fast)sum[1]+=fac*(KB/az-SB);
   }
 }
 return sum;
}
int main(int argc,char**argv){
 if(argc<3)return 1;
 int n=atoi(argv[1]),az=atoi(argv[2]);
 int order=argc>3?atoi(argv[3]):-2,power=argc>4?atoi(argv[4]):0;
 T shift=argc>5?strtold(argv[5],nullptr):.5L;
 if(n<2||az<2||power<0||shift<=0||shift>=1)return 1;
 fast=argc>6&&atoi(argv[6])!=0;
 auto R=solve(n,az,order,power,shift);
 printf("%.16Lg %.16Lg %.16Lg\n",R[0],R[1],R[0]+R[1]);
}
