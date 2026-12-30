// D5. Exact coordinates for the wide, soft secondary pair, with m=s34 minimum.
// softbase.hpp generated from v5d5.cpp. Event variables and kernels have type Real.
#include "softbase.hpp"
constexpr Real pi=3.141592653589793238462643383279502884L;
extern "C" void radial(int n,double* g,double* answer,int ns,int start,int type){
 init();control=3;halfpower=true;
 for(int it=0;it<n;it++,g+=8){
  const Real vlow=.03L,lv=-log(vlow),v=exp(-lv*g[1]),b=sqrt(1-v);
  const Real t=2*g[2]-1,u=sqrt((1-t*t)*v);
  const Real c=2*g[3]-1,s=sqrt(1-c*c),alpha=2*pi*g[4],phi=2*pi*g[5];
  V k={s,0,c,1},j={c*cos(phi),sin(phi),-s*cos(phi),0};
  for(int l=0;l<ns;l++,answer+=10){
   Real m=pow(Real(10),-start-l-Real(g[0])),lambda=sqrt(m/v);
   Real M2=1-2*lambda+m,M=sqrt(M2),E=1-lambda,p=lambda*b;
   Real xmin=max(2*m/M2,lambda*v/(E+p));
   Real lx=-log(xmin),x=exp(-lx*g[6]),q=m/(x*M2),L=log((1-q)/q);
   Real r=1/(1+exp(L*(1-2*g[7]))),X=1-x*(1-r);
   Real wt=2*lambda*lambda*b*M2*m*log(Real(10))*lv*x*x*lx*2*L*r*(1-r);
   if(type==1){
     // Alternate independent maps over the same domain.
     x=xmin+(1-xmin)*g[6]*g[6];
     q=m/(x*M2);r=q+(1-2*q)*g[7];X=1-x*(1-r);
     wt=2*lambda*lambda*b*M2*m*log(Real(10))*lv*x*2*(1-xmin)*g[6]*(1-2*q);
   }
   event a;
   a[2]=V{u*cos(alpha),u*sin(alpha),t+b,1+t*b}*(lambda/2);
   a[3]=V{0,0,p,lambda}-a[2];
   a[4]=k*(x/2);
   a[0]=k*(X/2-r)+j*sqrt(r*(1-r)*(1-x));a[0].e=X/2;
   a[1]=V{0,0,0,1}-a[0]-a[4];
   for(int i:{0,1,4}){auto h=a[i];a[i]={M*h.x,M*h.y,E*h.z-p*h.e,E*h.e-p*h.z};}
   Inv inv;Real mn=inv.fill(a);
   V sum={};
   Real err=0;
   for(auto h:a){sum=sum+h;err=max(err,abs(h.norm2()-h.e*h.e));}
   answer[9]=max({err,abs(1-sum.e),sqrt(sum.norm2()),abs(inv.s[2][3]/m-1)});
   answer[8]=wt;
   if(mn<inv.s[2][3])continue;
   answer[7]=wt;
   acc={};eval(a,1,4);
   int h=0;
   for(int ind:{27,28,29,9,13,17})answer[h++]=acc.d[ind]*(wt/128);
   answer[6]=1;
  }
 }
}
