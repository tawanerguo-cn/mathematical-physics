// Legendre moments of the full subtracted event and its mapped events.
#include "gen.hpp"
constexpr int MAXK=256;
static Real moments[MAXK],norm,eventW;
#if QUAD
#define ln6 logq
#define ex6 expq
#else
#define ln6 logl
#define ex6 expl
#endif
static int degree,events,probes;
static const Real loc[]={.01,.05,.1,.25,.5,.75,.9,.95,.99};
extern "C" void w6_(int *legs,V*p,Real*coef){
  events++;eventW=0;
  static Real t0[9]={};
  if(t0[0]==0)for(int i=0;i<9;i++)t0[i]=ln6(loc[i]/(1-loc[i]));
  for(int i=1;i<*legs;++i)for(int j=0;j<i;++j){
    V u=p[i]*(1/p[i].e),v=p[j]*(1/p[j].e);
    Real z=(u-v).norm2()/4,zb=(u+v).norm2()/4,t=z-zb;
    Real a=*coef*4*p[i].e*p[j].e*z*zb,b=0;
    eventW+=4*p[i].e*p[j].e*z*zb;
    if(probes&&z>0&&zb>0){
      Real logit=ln6(z/zb);
      Real base=*coef*2*p[i].e*p[j].e/(8*sqrt(2*PI6));
      for(int j=0;j<9;j++){
        Real x=loc[j],u=logit-t0[j],s=u*u;
        moments[degree+j]+=base*ex6(-s/2)*((s-10)*s+15)/(x*(1-x));
      }
    }
    norm+=a<0?-a:a;
    for(int k=0;k<degree;++k){
      moments[k]+=a;
      Real next=((2*k+1)*t*a-k*b)/(k+1);
      b=a;a=next;
    }
  }
  if(probes&&3*eventW>=1e-5L)moments[degree+9]+=eventW**coef;
}
extern "C" int scan6(int n,int count,int order,double *x,double *out){
  probes=order<0;if(probes)order=-order;
  if(order<1||order>MAXK||(probes&&order<=11))return -1;
  squared=(n==14); if(squared)n=4;
  auto r=histories(n);
  degree=order-(probes?11:0);
  for(int z=0;z<count;z++,x+=n==4?6:9,out+=3+order){
    event p={}; Inv s={};
    Real h=x[0];
    if(n==5&&h<.375)maps[int(h*16)].emit(p,x);
    else {if(n==5)h=(h-.375)/.625;r[int(h*r.size())].emit(n,p,x);}
    Real m=s.fill(p,n),inv=0;
    for(const auto& ch:r)inv+=ch.density(n,s);
    inv/=r.size();
    if(n==5){inv*=.625;for(auto &a:maps)inv+=a.density(s)/16;}
    Real jac=1/inv,outf[6]={};
    out[0]=jac; out[1]=m;
    norm=0;events=0;fill(moments,moments+order,Real(0));
    calc_(&n,p.data(),outf);
    if(probes&&n==4&&3*eventW>=1e-5L)moments[degree+10]=eventW*outf[4];
    if(events!=(n==4?3:23))return events+1;
    out[2]=norm*jac;
    for(int k=0;k<order;k++)out[k+3]=moments[k]*jac;
  }
  return 0;
}
