// Project a fixed z by integration by parts on the five-body measure.
// Include matching channels, sample and pdf via v5score.py.
#include "flowbase.hpp"
struct evt {double t[232],w[232];int n;};
static evt* cur;
static void addm(int n,const V*p,double a){
 V v[5];for(int i=0;i<n;i++){
  v[i]=p[i].unit();
  for(int j=0;j<i;j++){
   int k=cur->n++;
   cur->w[k]=a*2*p[i].e*p[j].e;
   cur->t[k]=log((v[i]-v[j]).norm2()/(v[i]+v[j]).norm2());
  }
 }
}
extern "C" void real5_(Inv*,V*,double*,int*);
static int nm,nwt;
static double mapped_min;
static V mom[5];static double gate[4];
extern "C" void storemom_(int*n,V*p){nm=*n;memcpy(mom,p,nm*sizeof(V));}
extern "C" double b40_(double*,double*,double*,double*,double*,double*);
static double b4(){
 double s[6];int h=0;
 for(int i=0;i<4;i++)for(int j=i+1;j<4;j++)
 s[h++]=(mom[i].unit()-mom[j].unit()).norm2()*mom[i].e*mom[j].e;
 return b40_(s,s+1,s+2,s+3,s+4,s+5);
}
extern "C" void storewt_(double *w){
 ++nwt;
 for (int a=0;a<nm;++a) for(int b=0;b<a;++b){
   double y=(mom[a].unit()-mom[b].unit()).norm2()*mom[a].e*mom[b].e;
   mapped_min=min(mapped_min,y);
 }
 if(nwt==1||nwt==3){
   double a=(mom[2].unit()-mom[3].unit()).norm2()*mom[2].e*mom[3].e;
   double x=a/gate[nwt],r=.5/(1+x*x);
   addm(4,mom,(1-r)*(*w));double den=b4();
   V P=mom[2]+mom[3],e=P.unit();e.e=0;V q=mom[2];
   mom[2]=e*q.dot3(e)+e.cross(q);mom[2].e=q.e;mom[3]=P-mom[2];
   addm(4,mom,r*(*w)*(b4()/den));return;
 }
 addm(nm,mom,*w);
}
static V H(int d,V p){
 constexpr double r=.7071067811865475244,s=.4082482904638630164;
 switch(d){
 case 0:return {r*p.x,-r*p.y,0,0};
 case 1:return {s*p.x,s*p.y,-2*s*p.z,0};
 case 2:return {r*p.y,r*p.x,0,0};
 case 3:return {r*p.z,0,r*p.x,0};
 case 4:return {0,r*p.z,r*p.y,0};
 }return {};
}
static void collect(const event &base,evt& out,int i,int j,double h,double cut){
 cur=&out;out.n=0;event q; double N=0,J=1;
 for(int k=0;k<5;++k){
  V p=base[k];V u=H(i,p)+H(j,p);
  V a=p+u*h+(H(i,u)+H(j,u))*(.5*h*h);
  a.e=sqrt(a.norm2());N+=a.e;J*=p.e/a.e;q[k]=a;
 }
 J/=pow(N,7);for(auto &p:q)p=p*(1/N);
 if(cut==0){addm(5,q.data(),J);return;}
 mapped_min=1;
 double sum=0;int which=1;
 for(int k=0;k<4;k++){
  if(k)swap(q[0],q[1]);if(k==2)swap(q[2],q[3]);
  Inv s;s.fill(q);auto&y=s.s;
  if(k==0)for(int a=1;a<5;++a)for(int b=0;b<a;b++){
   double x=clamp(y[a][b]/cut-1.,0.,1.);
   J*=x*x*x*(10+x*(6*x-15));
  }
  for(int a:{0,1}){int b=3-a,c=2+a;
   double U=y[a][4]+y[b][4]+y[a][b],r=y[a][4]*y[b][4]/(U*U);
   gate[1+2*a]=hypot(r,.001*sqrt(r))*(U+y[a][c]+y[c][b]+y[c][4]);
  }
  nwt=0;double red[2];real5_(&s,q.data(),red,&which);
  sum+=red[0]+red[1];
 }
 addm(5,q.data(),sum);
#ifndef RAWCUT
 double a=clamp(mapped_min/cut-1.,0.,1.);
 J*=a*a*a*(10+a*(6*a-15));
#endif
 for(int k=0;k<out.n;k++)out.w[k]*=J/128;
}
static constexpr int D=38;
static double zs[]={.01,.05,.1,.25,.5,.75,.9,.95,.99};
static void score(event &p,double h,double cut,double weight,double *r){
 evt base,A[15],B[15];collect(p,base,-1,-1,0,cut);
 for(int i=0;i<5;i++){collect(p,A[i],i,-1,h,cut);collect(p,B[i],i,-1,-h,cut);}
 int l=5;
 for(int i=1;i<5;i++)for(int j=0;j<i;j++,l++){
    collect(p,A[l],i,j,h,cut);collect(p,B[l],i,j,-h,cut);
 }
 for(int k=0;k<base.n;k++){
  double g[5],d[5],t=base.t[k],w=base.w[k],gg=0,tr=0,gw=0,b=0;
  if(abs(t)>16.)continue;
  for(int i=0;i<5;i++){
   g[i]=(A[i].t[k]-B[i].t[k])/(2*h);gg+=g[i]*g[i];
   d[i]=(A[i].t[k]+B[i].t[k]-2*t)/(h*h);tr+=d[i];
   b+=d[i]*g[i]*g[i];gw+=g[i]*(A[i].w[k]-B[i].w[k])/(2*h);
  }
  int id=5;for(int i=1;i<5;i++)for(int j=0;j<i;j++,id++){
    b+=g[i]*g[j]*((A[id].t[k]+B[id].t[k]-2*t)/(h*h)-d[i]-d[j]);
  }
  double div=(gw+w*(tr-2*b/gg))/gg;
  if(cut==0)r[36]=max(r[36],abs(gg-8));
  if(gg<1e-5)r[37]++;
  for(int j=0;j<9;j++){
    double z=zs[j],u=t-log(z/(1-z)),v=u*u;
    if(v>121)continue;
    double f=exp(-.5*v)/sqrt(2*M_PI),scale=weight/(z*(1-z));
    double kernel=f*((v-10)*v+15)/8;
    double primitive=copysign(.5*erfc(abs(u)*M_SQRT1_2),u)-f*(7-v)*u/8;
    r[j]+=scale*w*kernel;
    r[9+j]-=scale*div*primitive;
    // Smooth independent identity, K1 minus K0.75.
    double a=u/.75,c=a*a,l=exp(-.5*c)/sqrt(2*M_PI);
    double corr=.5*(erf(a*M_SQRT1_2)-erf(u*M_SQRT1_2))+(l*(7-c)*a-f*(7-v)*u)/8;
    r[18+j]+=scale*(w*(kernel-l*((c-10)*c+15)/6)-div*corr);
    r[27+j]+=scale*(w*kernel-div*primitive);
  }
 }
}
extern "C" void project5(int n,double*x,double*out,double h,double cut){
 for(int i=0;i<n;i++,x+=9,out+=D){
  event p;channels[int(x[0]*channels.size())].sample(p,x);
  Inv s;double m=s.fill(p);if(s.s[2][3]<=cut||s.s[0][1]<=cut)continue;
  double b=1./pdf(s);auto&y=s.s;
  bool pair=cut>0&&y[2][3]<.28*(y[2][3]+y[2][4]+y[3][4])&&y[2][3]<.03*pow(p[2].e+p[3].e,2);
  if(pair){
   event q=p;V P=q[2]+q[3],v=P.unit();v.e=0;
   for(int j=2;j<4;j++){V t=q[j];q[j]=v*t.dot3(v)+v.cross(t);q[j].e=t.e;}
   // Both indicators, including the cut, must be evaluated on the image.
   Inv a;if(a.fill(q)>cut)score(q,h,cut,b/2,out);b*=.5;
  }
  if(m>cut)score(p,h,cut,b,out);
 }
}
