static Real sums,real;
static V mom[5];
static int nm;
extern "C" void calc_(V*,Real*);
extern "C" void chan_(int*){}
extern "C" void storemom_(int*n,V*p){nm=*n;memcpy(mom,p,nm*sizeof(V));}
static inline Real measure(int n,const V*p){
 V d[5];for(int i=0;i<n;++i)d[i]=p[i]*(1/p[i].e);
 Real sum=0;
 for(int i=1;i<n;i++)for(int j=0;j<i;j++)
  sum+=p[i].e*p[j].e*(d[i]-d[j]).norm2()*(d[i]+d[j]).norm2();
 return sum/4;
}
#if WINDOW
#include "v7a_window.hpp"
#endif
extern "C" void storewt_(Real*w){
 sums+=measure(nm,mom)*(*w);
#if WINDOW
 angular(nm,mom,*w);
#endif
}
static Real value(event p){
#if WINDOW
  wx=Win{};
#endif
  sums=0;Real f[9]={};calc_(p.data(),f);real=measure(5,p.data())*f[0];
#if WINDOW
  angular(5,p.data(),f[0]);
#endif
  return real+sums;
}
#include "v7a_spin.hpp"
struct Est {
 Real old,ct;
#if WINDOW
 Win win;
#endif
};
static Est fold(event p, int &mask){
 Spin c(p,1);
 Est z={value(p),c.u};
#if WINDOW
 z.win=wx+c.win;
#endif
 if(image(p)){
   mask|=1;
   z.old=(z.old+value(p))/2;
   Spin d(p,1);
   z.ct=(z.ct+d.u)/2;
#if WINDOW
   z.win=(z.win+wx+d.win)*.5L;
#endif
 }
 return z;
}
static vector<History> paths(){
 vector<History> r;
 for(int g:{2,3,4})for(int h:{2,3,4})if(g!=h){
  int k=9-g-h;
  for(auto b:{Step{0,h,1},Step{0,h,g},Step{1,h,g}})
   for(auto c:{Step{0,k,1},Step{0,k,g},Step{1,k,g},Step{g,k,h},Step{0,k,h},Step{1,k,h}})
    r.emplace_back(Step{0,g,1},b,c);
 }
 return r;
}

// Draw a reduced q-qbar system with the middle gluon, then add each
// endpoint gluon. Inverting the first DAK resolves the other mapped
// collinear surfaces in the large-angle soft terms.
struct QQ {
 int j,l;
 void emit(event&p,const double*x)const{
   p[0]={0,0,.5,.5};p[1]={0,0,-.5,.5};
   Step{0,3,1}.emit(p,x[1],x[2],0,2);
   Step{0,l,1}.emit(p,x[3],x[4],x[5],2);
   V I=p[0],K=p[1],ni=I*(1/I.e),nk=K*(1/K.e);
   Real sh=.25*(ni-nk).norm2(),ch=.25*(ni+nk).norm2(),S=4*I.e*K.e*sh;
   V t1=ni.cross(nk).unit(),t2=(ni+nk)*(.5/sqrt(ch*sh));t2.e=sqrt(ch/sh);
   Real u=x[6]*x[6],v=(1-u)*x[7]*x[7],w=1-u-v,a,b,d;
   Gg::map(u,v,w,a,b,d);
   Real si=b*u+d*w,ri=u+w-si,sj=a*u+d*v,rj=u+v-sj;
   V perp=(t1*cos(2*M_PI*x[8])+t2*sin(2*M_PI*x[8]))*sqrt(S*sj*rj);
   p[j]=I*rj+K*sj+perp;
   p[0]=I*ri+K*si-perp*((b-d)/(a-d));
   p[1]=I+K-p[0]-p[j];
 }
 Real density(Inv f)const{
   auto &s=f.s;
   Real S=s[0][j]+s[1][j]+s[0][1],u=s[0][j]/S,v=s[1][j]/S,w=s[0][1]/S,a,b,c;
   Gg::map(u,v,w,a,b,c);
   for(int r:{l,3}){
     Real g=s[0][r],h=s[j][r],d=s[1][r];
     s[0][r]=s[r][0]=a*g+b*h+c*d;
     s[1][r]=s[r][1]=(1-a)*g+(1-b)*h+(1-c)*d;
   }
   s[0][1]=s[1][0]=S;
   Real d=Step{0,l,1}.density(f,2,3);
   return d*Step{0,3,1}.density(f,2)/(4*S*sqrt(u*v*(1-u)));
 }
};
#include "v7a_soft.hpp"
static constexpr QQ qq[2]={{2,4},{4,2}};
static constexpr double mix=.25,mgg=.125,ws=TAIL==2?.25:0.;
static const auto histories=paths();
static Real density(Inv f){
  Real prob=0;
  for(auto &h:histories){
    Inv t=f;
    Real v=h.c.density(t,4,h.l,h.m);
#if BALANCE
    Inv t1=t;
    Real plain=h.b.density(t1,2,h.sp);
    Real tail=h.b.density(t,6,h.sp);
    v*=(48*plain+136*tail)/184;
#else
    v*=h.b.density(t,TAIL?6:2,h.sp);
#endif
    prob+=v*h.a.density(t,2);
  }
  prob*=(1-mix)/histories.size();
  for(auto& h:gc)prob+=mgg/4*h.density(f);
  for(auto& h:qq)prob+=(mix-mgg)/2*h.density(f);
#if BALANCE
  prob*=Real(184)/208;
  for(auto &h:soft)prob+=Real(4)/208*h.density(f);
#else
  prob*=1-ws;
  if(ws>0)for(auto &h:soft)prob+=ws*h.density(f)/6;
#endif
  return prob;
}
static event draw(double *x){
  event p={};
  if(x[0]<ws){soft[int(x[0]*6/ws)].emit(p,x);return p;}
  Real t=(x[0]-ws)/(1-ws);
  if(t<mgg)gc[int(t*4/mgg)].emit(p,x);
  else if(t<mix)qq[int((t-mgg)*2/(mix-mgg))].emit(p,x);
  else {
   auto h=histories[int((t-mix)*histories.size()/(1-mix))];
   p[0]={0,0,.5,.5};p[1]={0,0,-.5,.5};
   h.a.emit(p,x[1],x[2],0,2);
   h.b.emit(p,x[3],x[4],x[5],TAIL?6:2);
   h.c.emit(p,x[6],x[7],x[8],4);
  }
  return p;
}
extern "C" void run(int N,double *x,double *out,double cut){
 for(int z=0;z<N;z++,x+=9,out+=12){
  event p=draw(x);Inv f={};
  Real m=f.fill(p,5);out[0]=m;
  if(m<=cut||(TAIL&&m>1.e-6))continue;
  Real prob=density(f);
  int mask=0;
  Est y=fold(p,mask);out[1]=1/prob;
  out[5]=real/prob;
  Real e[]={p[2].e*2,p[3].e*2,p[4].e*2};sort(e,e+3);
  for(int i=0;i<3;++i)out[6+i]=e[i];
  for(int i=1;i<5;++i)for(int j=0;j<i;++j)if(f.s[i][j]==m){
   out[9]=(j+1)*10+i+1;
   out[10]=m/(4*p[i].e*p[j].e);
  }
  out[11]=measure(5,p.data());
  if(twirl(p,f,m)){mask|=2;Inv t{};t.fill(p,5);prob=(prob+density(t))/2;auto a=fold(p,mask);y.old=(y.old+a.old)/2;y.ct=(y.ct+a.ct)/2;}
  out[2]=(y.old+y.ct)/prob;out[4]=y.old/prob;out[3]=mask;
 }
}
extern "C" int emit(double*x,Real*out){
 event p=draw(x);Inv f={};
 Real m=f.fill(p,5);int n=0;
 for(int j=0;j<2;++j){
   event q=p;
   memcpy(out+20*n++,q.data(),sizeof(q));
   if(image(q))memcpy(out+20*n++,q.data(),sizeof(q));
   if(!twirl(p,f,m))break;
 }
 return n;
}

#if WINDOW
extern "C" void runw(int N,double*x,double*out,double cut){
 initialize();
 for(int z=0;z<N;z++,x+=9,out+=12){
  event p=draw(x);Inv f={};Real m=f.fill(p,5);out[0]=m;
  if(m<=cut||m>1.e-6)continue;
  Real prob=density(f);int mask=0;
  Est y=fold(p,mask);out[1]=real/prob;
  if(twirl(p,f,m)){
   Inv t{};t.fill(p,5);prob=(prob+density(t))/2;
   auto a=fold(p,mask);y.old=(y.old+a.old)/2;y.ct=(y.ct+a.ct)/2;
   y.win=(y.win+a.win)*.5L;
  }
  out[2]=(y.old+y.ct)/prob;
  for(int j=0;j<9;j++)out[3+j]=y.win.v[j]/prob;
 }
}
#endif
#if WINDOW
extern "C" void winprobe(Real *in,Real *out){
 initialize();
 event p;memcpy(p.data(),in,sizeof(p));
 Real sum=value(p);Win old=wx;
 Spin sp(p,1);
 wx=Win{};angular(5,p.data(),real/measure(5,p.data()));
 out[0]=sum;out[10]=sum+sp.u;out[20]=real;out[30]=measure(5,p.data());
 for(int j=0;j<9;j++){
    out[j+1]=old.v[j];out[j+11]=old.v[j]+sp.win.v[j];
    out[j+21]=wx.v[j];out[j+31]=sp.win.v[j];
 }
}
extern "C" void wratio(Real *p_,Real *out){
 initialize();V *p=reinterpret_cast<V*>(p_);
 wx=Win{};angular(3,p,1/measure(3,p));
 Win z=at_three(1-2*p[2].e,1-2*p[1].e);
 for(int j=0;j<9;j++){out[j]=wx.v[j];out[9+j]=z.v[j];}
}
#endif
