#pragma once
#include "v4b_geom.hpp"
#include "tree.inc"
// xlc, xld, xle from setup(), virtZQ.f. Only arguments needed in uc12.
// Li2(x)=t-t^2/4+sum B_{2n}t^{2n+1}/(2n+1)! for t=-log(1-x).
inline T li0(T x){
  T t=-log1pl(-x),h=t*t;
  return t*(1-t/4+h*(1.L/36+h*(-1.L/3600+h*(1.L/211680+h*(-1.L/10886400+h*(1.L/526901760+
   h*(-691.L/16999766784000+h*(1.L/1120863744000+h*(-3617.L/181400588328960000+h*(43867.L/97072790126247936000.L))))))))));
}
inline T li(T x){if(x<=.5L)return li0(x);if(x==1)return pi*pi/6;return pi*pi/6-logl(x)*log1pl(-x)-li0(1-x);}
inline T rli(T x,T y){return li(x<.5L?1-y:1-x)+li(x<.5L?1-x:1-y)+logl(x)*logl(y)-pi*pi/6;}
inline T c1(T v,T d){return log1pl(d/v)/d;}
inline T c2(T v,T d,T l){return d>1e-7L*v?(1-v*l)/d:(.5L-d/v/3+sq(d/v)/4)/v;}
inline T uc(T s12,T s13,T s14,T s23,T s24,T s34){
 T a=s12,b=s13,c=s14,d=s23,e=s24,f=s34;
 T s134=b+c+f,s234=d+e+f,s1234=a+b+c+d+e+f;
 T u=s134,v=s234,h=s1234;
 T lc1_1234=c1(v,a+b+c),lc1_2134=c1(u,a+d+e),lc1_134=c1(f,b+c),lc1_234=c1(f,d+e),
   lc1_314=c1(c,b+f),lc1_423=c1(d,e+f);
 T lc2_1234=c2(v,a+b+c,lc1_1234),lc2_2134=c2(u,a+d+e,lc1_2134),
   lc2_134=c2(f,b+c,lc1_134),lc2_234=c2(f,d+e,lc1_234);
 T den=(b+c)*(d+e)-f*a;
 T lcd0_1342=logl((u*v)/(f*h))/den,lcd1_1342=(u*lc1_2134-f*lc1_234)/den,
   lcd1_2341=(v*lc1_1234-f*lc1_134)/den,lcd2_1342=(u*lc2_2134-f*lc2_234)/den,
   lcd2_2341=(v*lc2_1234-f*lc2_134)/den;
 T lam2=sq(a+b+e+f)-4*c*d,lam=sqrtl(lam2);
 T ap=(a+b+e+f+2*d+lam)/(2*h),am=d/(h*ap),bm=(a+b+e+f+2*c+lam)/(2*h),bp=c/(h*bm);
 T lc0_1423=(logl(d/h)*logl(bp/bm)+2*(ap<.5L?li0(ap):pi*pi/6-logl(ap)*logl(bp)-li0(bp))-2*li(am))/lam;
 T lc1_1423=-(c*(h-c+d)*lc0_1423-(h-c-d)*logl(h/d)-2*c*logl(h/c))/lam2,
   lc1_2314=-(d*(h-d+c)*lc0_1423-(h-c-d)*logl(h/c)-2*d*logl(h/d))/lam2;
 T ls=(d*lc1_1423+c*lc1_2314)/2;
 T ld0_143=rli(c/u,f/u),ld0_234=rli(d/v,f/v),ld1_143=ld0_143/b,ld1_234=ld0_234/e;
 T dd=(d*f*ld1_234+d*logl(d/v)+f*logl(f/v))/e;
 T ld21_234=-(dd+f*lc1_234)/d,ld21_432=-(dd+d*lc1_423)/f;
 T ld0_1423=li(1-v/h)-li(1-d/v)+.5L*logl(v*v/(h*d))*logl(c/h);
 T ld0_2314=li(1-u/h)-li(1-c/u)+.5L*logl(u*u/(h*c))*logl(d/h);
 T q=-v/((a+b)*(e+f)-c*d),qn=-u/((a+e)*(b+f)-c*d);
 T m=h+d-c-2*h*d/v;
 T l1=q*(ld0_1423+m*lc0_1423/2),l2=qn*(ld0_2314+(h+c-d-2*h*c/u)*lc0_1423/2);
 T ld1_1423=-l1-lc0_1423,ld1_2314=-l2-lc0_1423;
 T term=q/2*(c*v*l1+m*ls+c/2*logl(h/c)+v*logl(h/v)-d/2*logl(h/d))+ls;
 T ld21_1423=-2/v*term-lc1_1423,ld22_1423=2/v/c*(a+b+c)*term-v/c*lc1_423+h/c*lc1_1423,
   ld24_1423=2/v/c*(d-v)*term-v/c*lc1_1234+d/c*lc1_1423;
 T le1_1432=(ld0_143+ld0_2314-ld0_234-ld0_1423)/den;
 T uc12=0;
 #include "uc12.inc"
 return uc12;
}
inline T SD(T x,T y,T f){T W=x+y+f;return (2*y/(x*f)+((y*f+f*f)/x+x*y/f+2.5L*W+f/2)/(W*W));}
