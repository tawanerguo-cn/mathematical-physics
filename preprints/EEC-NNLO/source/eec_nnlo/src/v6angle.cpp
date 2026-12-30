// Five-body angular IBP. Share the signed EERAD callbacks and SL(3) generators.
#include "anglebase.hpp"
#include "v6fallback.hpp"
static constexpr int D=59;
static double zs[]={.01,.05,.1,.25,.5,.75,.9,.95,.99};
struct Op {double f, df;}; // f=chi(G)/G
static Op inverse(double G,double a){
 if(G>=a)return {1/G,-1/(G*G)};
 return {(2-G/a)/a,-1/(a*a)};
}
struct Test { double K,P,H; };
static Test kernel(double u,double h){
 double x=u/h,y=x*x,f=exp(-.5*y)*.39894228040143267794;
 double tail=.5*erfc(abs(x)*M_SQRT1_2);
 // P'=delta-K and H'=P. Integrate phi (7x-x^3)/8 from x to infinity.
 return {f*((y-10)*y+15)/(8*h),copysign(tail,x)-f*(7-y)*x/8,
         h*(abs(x)*tail-f*(3+y)/8)};
}
static void angular(event &p,double h,double cut,double weight,double *r,double a){
 gatecut=cut;evt base,A[15],B[15];collect(p,base,-1,-1,0,cut);
 if(!useful)return;
 for(int i=0;i<5;i++){collect(p,A[i],i,-1,h,cut);collect(p,B[i],i,-1,-h,cut);}
#ifdef SPARSE
 for(int k=0;k<base.n;k++){
  double G=0;
  for(int i=0;i<5;i++){double g=(A[i].t[k]-B[i].t[k])/(2*h);G+=g*g;}
  if(G>=a||abs(base.t[k])>17.)continue;
  double w=base.w[k]*pow(1-G/a,2);
  double div=extra(p,k,base.t[k],w,h,cut,a);
  for(int j=0;j<9;j++){
   double z=zs[j],u=base.t[k]-log(z/(1-z)),scale=weight/(z*(1-z));
   if(abs(u)>11.)continue;
   Test f=kernel(u,1.),q=kernel(u,.75);
   double sm=scale*w*f.K, corr=-scale*div*f.P;
   r[j]+=sm;r[9+j]+=corr;r[18+j]+=sm+corr;
   r[36+j]+=sm+corr;r[45+j]+=scale*(w*(f.K-q.K)-div*(f.P-q.P));
  }
  r[54]++;
 }
 return;
#endif
 int l=5;
 for(int i=1;i<5;i++)for(int j=0;j<i;j++,l++){
    collect(p,A[l],i,j,h,cut);collect(p,B[l],i,j,-h,cut);
 }
 for(int k=0;k<base.n;k++){
  double g[5],d[5],t=base.t[k],w=base.w[k],G=0,tr=0,gw=0,b=0,L=0;
  if(abs(t)>17.)continue;
  for(int i=0;i<5;i++){
   g[i]=(A[i].t[k]-B[i].t[k])/(2*h);G+=g[i]*g[i];
   d[i]=(A[i].t[k]+B[i].t[k]-2*t)/(h*h);tr+=d[i];
   b+=d[i]*g[i]*g[i];gw+=g[i]*(A[i].w[k]-B[i].w[k])/(2*h);
   L+=(A[i].w[k]+B[i].w[k]-2*w)/(h*h);
  }
  int id=5;for(int i=1;i<5;i++)for(int j=0;j<i;j++,id++){
   b+=g[i]*g[j]*((A[id].t[k]+B[id].t[k]-2*t)/(h*h)-d[i]-d[j]);
  }
  Op op=inverse(G,a);
  double div=op.f*(gw+w*tr)+2*w*b*op.df;
  double chi=G<a?G*op.f:1.;
  if(G<a){
     r[54]++;r[57]+=weight*w*(1-chi)*2*exp(-abs(t))/pow(1+exp(-abs(t)),2);
#ifndef PRIMARY
     div+=extra(p,k,t,w*(1-chi),h,cut,a);chi=1;
#endif
  }
  if(cut==0)r[55]=max(r[55],abs(G-8));
  // Identity using only the original five shears. 2nd primitive is continuous.
  // Original first-order score plus (L H + gw P)/8 has the same expectation.
  for(int j=0;j<9;j++){
    double z=zs[j],u=t-log(z/(1-z)),scale=weight/(z*(1-z));
    if(abs(u)>11.)continue;
    Test f=kernel(u,1.),q=kernel(u,.75);
    double sm=scale*w*chi*f.K, corr=-scale*div*f.P;
    double dn=scale*(L*f.H+gw*f.P)/8;
    r[j]+=sm;r[9+j]+=corr;r[18+j]+=sm+corr;
    r[27+j]+=dn;r[36+j]+=sm+corr+dn;
    r[45+j]+=scale*(w*chi*(f.K-q.K)-div*(f.P-q.P));
  }
  double z=1/(1+exp(-t));
  r[56]+=weight*w*2*z*(1-z);
  if(G<1)r[58]++;
 }
}
extern "C" void project6(int n,double*x,double*out,double h,double cut,double a){
 for(int i=0;i<n;i++,x+=9,out+=D){
  event p;channels[int(x[0]*channels.size())].sample(p,x);
  Inv s;double m=s.fill(p);if(s.s[2][3]<=cut||s.s[0][1]<=cut)continue;
  double b=1./pdf(s);auto&y=s.s;
  double d=y[2][3]+y[2][4]+y[3][4];
  bool pair=cut>0&&y[2][3]<.28*d&&y[2][3]<.03*pow(p[2].e+p[3].e,2);
  bool triple=cut>0&&d<.12*pow(p[2].e+p[3].e+p[4].e,2);
  b/=(1+pair)*(1+triple);
  for(int u=0;u<=triple;u++)for(int v=0;v<=pair;v++){
   event q=p;
   for(int w=3;w>=2;w--)if(w==3?u:v){
    V P=q[2]+q[3];if(w==3)P=P+q[4];V ax=P.unit();ax.e=0;
    for(int j=2;j<2+w;j++){V t=q[j];q[j]=ax*t.dot3(ax)+ax.cross(t);q[j].e=t.e;}
   }
   Inv a0;if(a0.fill(q)>cut)angular(q,h,cut,b,out,a);
  }
 }
}
