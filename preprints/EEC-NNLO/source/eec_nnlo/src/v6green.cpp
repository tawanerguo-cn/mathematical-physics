// Check the angular Casimir identity against direct SL flow on the actual D tree.
#include "anglebase.hpp"
static constexpr int P=9;
static double zs[]={.01,.05,.1,.25,.5,.75,.9,.95,.99};
static double hard(event p,double eta){
 if(eta==0)return 1;
 Inv s;s.fill(p);double f=1,sum=0;
 for(int j=1;j<5;j++)for(int i=0;i<j;i++)
  f*=s.s[i][j]/(s.s[i][j]+eta);
 for(int i=0;i<4;i++){
  if(i)swap(p[0],p[1]);if(i==2)swap(p[2],p[3]);
  s.fill(p);double red[2];int raw=0;
  real5_(&s,p.data(),red,&raw);sum+=red[0]+red[1];
 }
 return f*f*sum/128;
}
static void adjoint(event p,double eta,double h,double *w,double *theta){
 for(int l=-5;l<=5;l++){
  event q;double t=(l>0?h:(l<0?-h:0)),J=1,N=0;int k=abs(l)-1;
  for(int i=0;i<5;i++){
   V v=p[i],u=H(k,v);
   v=v+u*t+H(k,u)*(.5*t*t);v.e=sqrt(v.norm2());
   N+=v.e;J*=p[i].e/v.e;q[i]=v;
  }
  for(auto &v:q)v=v*(1/N);
  J*=hard(q,eta)*pow(N,-7)*(l==0?-10.:1.)/(h*h);
  int b=0;for(int i=0;i<5;i++)for(int j=0;j<i;j++,b++){
   w[b]+=J*2*q[i].e*q[j].e;
   if(!l){V a=p[i].unit(),c=p[j].unit();
    theta[b]=2*atan2(sqrt((a-c).norm2()),sqrt((a+c).norm2()));}
  }
 }
}
static double direct(event p,int i,int j,double eta,double shift){
 // Push the detector pair through the exact finite SL flow at this shift.
 V a=p[i].unit(),b=p[j].unit(),x=(a+b).unit(),y=(a-b).unit();
 x.e=0;y.e=0;
 double N=0,J=1;
 for(int k=0;k<5;k++){
  V v=p[k];
  v=v+x*(x.dot3(v)*expm1(-.25*shift))+y*(y.dot3(v)*expm1(.25*shift));
  v.e=sqrt(v.norm2());N+=v.e;
  if(k!=i&&k!=j)J*=p[k].e/v.e;
  p[k]=v;
 }
 for(auto &v:p)v=v*(1/N);
 return pow(N,-7)*J*2*p[i].e*p[j].e*hard(p,eta);
}
extern "C" void compare(int n,double*x,double*out,double h,double eta){
 for(int it=0;it<n;it++,x+=9,out+=2*P+2){
  event p;channels[int(x[0]*channels.size())].sample(p,x);Inv s;s.fill(p);
  double prob=1/pdf(s);
  double w[10]={},theta[10]={};
  adjoint(p,eta,h,w,theta);
  double mat=hard(p,eta);
  int id=0;for(int i=0;i<5;i++)for(int j=0;j<i;j++,id++){
   double u=theta[id],t=2*log(tan(u*.5)),c=sin(u);
   out[2*P]+=prob*mat*p[i].e*p[j].e*c*c;
   out[2*P+1]-=prob*w[id]*u*(M_PI-u)/8; // Delta theta(pi-theta) = -4 sin^2 theta
   for(int a=0;a<P;a++){
    double z=zs[a],v=2*asin(sqrt(z)),d=sin(v);
    // Either affine homogeneous solution is a zero-expectation control.
    double G=-max(0.,v<=M_PI/2?v-u:u-v);
    out[a]-=prob*w[id]*G/(d*d*d);
    double shift=log(z/(1-z))-t,xs=shift/2;
    if(abs(xs)<1)out[a+P]+=prob*15./32*(1-xs*xs)*(1-xs*xs)*direct(p,i,j,eta,shift)/(z*(1-z));
   }
  }
 }
}
