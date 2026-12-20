// Exact compact coordinates on the high-variance 34-collinear and soft-5 region.
#include "softbase.hpp"
constexpr Real pi=3.1415926535897932384626433832795L;
static void turn(event&p,int n){
 V P=p[2]+p[3];if(n==3)P=P+p[4];V a=P.unit();a.e=0;
 for(int i=2;i<n+2;i++){V q=p[i];p[i]=a*q.dot3(a)+a.cross(q);p[i].e=q.e;}
}
extern "C" void radial(int n,double*g,double *answer,int ns,int start,int type){
 init();control=3;halfpower=true;
 for(int it=0;it<n;it++,g+=8){
  const Real t=2*g[4]-1,phi=2*pi*g[5],az=2*pi*g[7];
  Real z=g[6],y=1-z,dc=1,c=2*z-1;
  if(type==0){dc=6*z*y;c=2*z*z*(1+2*y)-1;}
  const Real s=sqrt(1-c*c);
  for(int l=0;l<ns;l++,answer+=10){
   Real m=pow(Real(10),-start-l-Real(g[0]));
   Real lo=sqrt(m/Real(.03)),L=-log(2*lo),lam=lo*exp(g[1]*L);
   Real v=m/(lam*lam),b=sqrt(1-v),a=(Real(1)/Real(.28)-1)*v/2;
   Real tl=a/(1+b),Lt=log(Real(.1)/tl),tau=tl*exp(g[2]*Lt);
   Real d0=max(v/(1+b),a/tau),d1=min(1+b,(Real(.12)*(1+tau)*(1+tau)-v)/(2*tau));
   if(d0>=d1)continue;
   Real Ld=log(d1/d0),d=d0*exp(g[3]*Ld),c5=(1-d)/b,s5=sqrt(max(Real(0),1-c5*c5));
   Real e=lam*tau,u=sqrt((1-t*t)*v);
   event p;
   p[2]=V{u*cos(phi),u*sin(phi),t+b,1+t*b}*(lam/2);
   p[3]=V{0,0,lam*b,lam}-p[2];p[4]={e*s5,0,e*c5,e};
   V K=p[2]+p[3]+p[4];Real E=1-lam-e,h=1-2*(lam+e)+m+2*lam*e*d;
   if(h<m)continue;
   Real M=sqrt(h),k=sqrt(K.norm2());
   V Z=K.unit(),X={Z.z,0,-Z.x,0},Y={0,1,0,0};Z.e=0;
   p[0]=(Z*(E*c-k)+(X*cos(az)+Y*sin(az))*(s*M))*.5;p[0].e=(E-k*c)/2;
   p[1]=V{0,0,0,1}-K-p[0];
   Real wt=8*pow(lam,4)*tau*tau*d*m*log(Real(10))*L*Lt*Ld*dc;
   answer[8]=wt;
   Real err=0;
   for(auto h:p)err=max(err,abs(h.norm2()-h.e*h.e));
   Inv r;r.fill(p);answer[9]=max({err,abs(r.s[2][3]/m-1),abs((r.s[2][4]+r.s[3][4])/(2*lam*e*d)-1)});
   for(int j=0;j<4;j++){
    event q=p;
    if(j&1)turn(q,2);
    if(j&2)turn(q,3);
    Inv inv;Real mn=inv.fill(q);
    if(mn<inv.s[2][3])continue;
    answer[7]+=wt/4;
    acc={};eval(q,1,4);
    int k=0;
    for(int ind:{27,28,29,9,13,17})answer[k++]+=acc.d[ind]*(wt/512);
    answer[6]+=.25;
   }
  }
 }
}
