// Finite EEC NNLO layer D, Q=1. Evaluate the EERAD3 primitives via v5d5_build.py.
// Process parallelism only, since Fortran commons are global.
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <algorithm>
#include <array>
using namespace std;
struct V { double x,y,z,e;
 V operator+(const V& p)const{return {x+p.x,y+p.y,z+p.z,e+p.e};}
 V operator-(const V& p)const{return {x-p.x,y-p.y,z-p.z,e-p.e};}
 V operator*(double s)const{return {s*x,s*y,s*z,s*e};}
 V cross(const V& p)const{return {y*p.z-z*p.y,z*p.x-x*p.z,x*p.y-y*p.x,0};}
 double dot3(const V& p)const{return x*p.x+y*p.y+z*p.z;}
 double norm2()const{return dot3(*this);}
 V unit()const{return (*this)*(1/sqrt(norm2()));}
};
using event=array<V,5>;
struct Inv {double s[5][5];
 double fill(const event&p){double m=2.; for(int i=0;i<5;++i){s[i][i]=0; for(int j=0;j<i;j++){
  double z=(p[i]*(1/p[i].e)-p[j]*(1/p[j].e)).norm2()*p[i].e*p[j].e;
  m=min(m,z);s[i][j]=s[j][i]=z;
 }} return m;}
};
struct Step {int i,j,k;
 void emit(event&p,double u,double v,double w,int a) const {
  V I=p[i],K=p[k],ni=I*(1/I.e),nk=K*(1/K.e);
  double y=u*u,z=v*v; if(a==3)y*=u,z*=v;
  double sh2=.25*(ni-nk).norm2(),ch2=.25*(ni+nk).norm2(),S=4*I.e*K.e*sh2;
  V t1,t2;
  if(ch2<1e-28){t1={1,0,0,0}; t2={0,1,0,0};}
  else{ t1=ni.cross(nk).unit();t2=(ni+nk)*(.5/sqrt(ch2*sh2));t2.e=sqrt(ch2/sh2); }
  V T=(t1*cos(2*M_PI*w)+t2*sin(2*M_PI*w))*sqrt(y*z*(1-z)*S);
  p[i]=I*(1-z)+K*(z*y)+T; p[j]=I*z+K*((1-z)*y)-T;p[k]=K*(1-y);
 }
 double density(Inv &f,int a, int l=-1,int m=-1)const{
  auto&s=f.s; double A=s[i][j],B=s[j][k],C=s[i][k],U=B+C,S=A+U;
  double yz=A*B/(S*U);
  if(l>=0) {
   for(int r:{l,m})if(r>=0){
    s[i][r]=s[r][i]=s[i][r]+s[j][r]-(A/U)*s[k][r];
    s[k][r]=s[r][k]=s[k][r]*S/U;
   }
   s[i][k]=s[k][i]=S;
  }
  return (a==2?.25/sqrt(yz):cbrt(yz)/(9*yz))/U;
 }
};
struct Ch {Step one,two,three; int spectator,L,M;
 Ch(Step last,Step middle):two(middle),three(last){
   int left[3],cnt=0;
   for(int r=0;r<5;++r)if(r!=last.i&&r!=last.j&&r!=last.k)left[cnt++]=r;
   L=left[0];M=left[1];
   for(int r=0;r<5;++r)if(r!=last.j&&r!=middle.i&&r!=middle.j&&r!=middle.k)spectator=r;
   for(int r=2;r<5;++r)if(r!=last.j&&r!=middle.j)one={0,r,1};
 }
 void sample(event&p,const double*x)const{
  p[0]={0,0,.5,.5};p[1]={0,0,-.5,.5};
  one.emit(p,x[1],x[2],0,2);two.emit(p,x[3],x[4],x[5],2);three.emit(p,x[6],x[7],x[8],3);
 }
 double pdf(Inv f) const{
  double b=three.density(f,3,L,M);
  b*=two.density(f,2,spectator);
  return b*one.density(f,2);
 }
};
#include <vector>
static const vector<Ch> channels=[]{
 vector<Ch> c;
 for(int a:{0,1})for(int b:{2,3})for(int i:{0,1})for(int j:{2,3})
 c.emplace_back(Step{a,4,b},Step{i,j,5-j});
 for(int b:{2,3})for(int i:{0,1}){
 c.emplace_back(Step{4,b,5-b},Step{i,5-b,4});c.emplace_back(Step{4,b,5-b},Step{i,4,5-b});}
 for(int b:{2,3})for(int i:{0,1})for(int j:{0,1}){
 c.emplace_back(Step{i,b,5-b},Step{j,5-b,4});c.emplace_back(Step{i,b,5-b},Step{j,4,5-b});}
 for(int b:{2,3})for(int i:{0,1}){
 c.emplace_back(Step{5-b,b,4},Step{i,5-b,4});c.emplace_back(Step{5-b,b,4},Step{i,4,5-b});
 for(int j:{0,1})c.emplace_back(Step{5-b,b,i},Step{j,4,5-b});}
 return c;
}();
static double pdf(const Inv&s){double b=0;for(auto&c:channels)b+=c.pdf(s);return b/channels.size();}
static double zs[]={.01,.05,.1,.25,.5,.75,.9,.95,.99},hs[]={.6,1.,1.4};
constexpr int D=32, T=640, NX=20*T; // spacing 1/T
struct Row {double d[D];};
static Row table[2*NX+4];static bool ready=false;
static void init(){
 if(ready)return;
 for(int n=-NX-1;n<=NX+2;n++) {
  auto &r=table[n+NX+1];double t=n/(double)T;
  int j=0; for(double h:hs)for(double z:zs){
   double u=(t-log(z/(1-z)))/h,v=u*u;
   r.d[j++]=exp(-.5*v)/sqrt(2*M_PI)*((v-10)*v+15)/(8*h*z*(1-z));
  }
  double z=1/(1+exp(-t));double f=2*z*(1-z);
  for(;j<D;++j,f*=z)r.d[j]=f;
 }
 ready=true;
}
static Row acc; static int nm,nwt;static V mom[5];
static void measure(int n,const V*p,double weight){
 V dir[5];for(int i=0;i<n;i++)dir[i]=p[i]*(1/p[i].e);
 for(int i=1;i<n;i++)for(int j=0;j<i;j++){
  double r=(dir[i]-dir[j]).norm2(),s=(dir[i]+dir[j]).norm2();
  double t=T*log(r/s), w=weight*2*p[i].e*p[j].e;
  if(!(fabs(t)<NX)){double z=r/(r+s);w*=2*r*s/((r+s)*(r+s));for(int k=27;k<D;++k,w*=z)acc.d[k]+=w;continue;}
  int nt=floor(t);double a=t-nt;
  double A=-w*a*(a-1)*(a-2)/6.,B=w*(a+1)*(a-1)*(a-2)*.5,C=-w*(a+1)*a*(a-2)*.5,F=w*(a+1)*a*(a-1)/6.;
  auto *tb=table+nt+NX;
  for(int k=0;k<D;++k)acc.d[k]+=A*tb[0].d[k]+B*tb[1].d[k]+C*tb[2].d[k]+F*tb[3].d[k];
 }
}
extern "C" void real5_(Inv*,V*,double*,int*);
extern "C" void storemom_(int *n,V *p){nm=*n;memcpy(mom,p,nm*sizeof(V));}
extern "C" double b40_(double*,double*,double*,double*,double*,double*);
static double trigger[4],low[4];static int control=1;static bool halfpower=false;
static double B4(){
 double s[6];int h=0;
 for(int i=0;i<4;i++)for(int j=i+1;j<4;j++)
 s[h++]=(mom[i]*(1/mom[i].e)-mom[j]*(1/mom[j].e)).norm2()*mom[i].e*mom[j].e;
 return b40_(s,s+1,s+2,s+3,s+4,s+5);
}
extern "C" void storewt_(double *w){
 ++nwt;
 if(control&&(nwt==1||nwt==3)){
  double a=(mom[2]*(1/mom[2].e)-mom[3]*(1/mom[3].e)).norm2()*mom[2].e*mom[3].e;
  if(a<trigger[nwt]&&(control!=2||a>=low[nwt])){
   measure(nm,mom,(control==2?-.5:.5)*(*w));double den=B4();
   V P=mom[2]+mom[3],r=P.unit();r.e=0;
   V q=mom[2];mom[2]=r*q.dot3(r)+r.cross(q);mom[2].e=q.e;mom[3]=P-mom[2];
   measure(nm,mom,.5*(*w)*(B4()/den));return;
  }
 }
 if(control!=2)measure(nm,mom,*w);
}
static double eval(event p,int which,int nsym=4){
 double tot=0;
 for(int h=0;h<nsym;h++){
  if(h)swap(p[0],p[1]); if(h==2)swap(p[2],p[3]);
  Inv s;s.fill(p); double R[2]; nwt=0;
  auto&y=s.s;
  double U=y[0][4]+y[3][4]+y[0][3];
  trigger[1]=(y[0][4]/U)*(y[3][4]/U)*(U+y[0][2]+y[2][3]+y[2][4]);
  U=y[1][4]+y[2][4]+y[1][2];
  trigger[3]=(y[1][4]/U)*(y[2][4]/U)*(U+y[1][3]+y[2][3]+y[3][4]);
  if(control>1){low[1]=trigger[1];low[3]=trigger[3];}
  if(halfpower){
   trigger[1]=sqrt(y[0][4]*y[3][4])/(y[0][4]+y[3][4]+y[0][3])*(y[0][4]+y[3][4]+y[0][3]+y[0][2]+y[2][3]+y[2][4]);
   trigger[3]=sqrt(y[1][4]*y[2][4])/U*(U+y[1][3]+y[2][3]+y[3][4]);
  }
  if(control>1){
   for(int i:{1,3})trigger[i]=max(low[i],.001*trigger[i]);
   if(control==2&&trigger[1]==low[1]&&trigger[3]==low[3])continue;
  }
  real5_(&s,p.data(),R,&which);
  if(which&&nwt!=9)abort();
  tot+=R[0]+R[1];
 }
 if(which&&control!=2)measure(5,p.data(),tot);
 return tot/(32*nsym);
}
extern "C" void testpoint(double*x,event*p,Inv*s,double*r){
 init();control=1;halfpower=false;channels[(int)(x[0]*channels.size())].sample(*p,x);s->fill(*p);r[0]=eval(*p,0);r[1]=1./pdf(*s);
 acc={};eval(*p,1);for(int k=0;k<D;k++)r[k+2]=acc.d[k]/128;
 acc={};measure(5,p->data(),1);for(int k=0;k<D;k++)r[k+34]=acc.d[k];
}
static void rotate(event&p,int n){
 V P=p[2]+p[3];if(n==3)P=P+p[4];V a=P.unit();a.e=0;
 for(int i=2;i<n+2;i++){V q=p[i];p[i]=a*q.dot3(a)+a.cross(q);p[i].e=q.e;}
}
// Same Sobol point for all cuts. Every rotated image is tested separately.
extern "C" int scan(int N,double *x,double *res,int mode,int nc,double *cuts){
 // 2: uv, 3: sqrt(uv), 4: narrow minus uv, 5: narrow (full), 6: narrow shell through 1e-7.
 init();control=(mode>=4?min(3,mode-2):(mode>=0));halfpower=(mode>=3);int bad=0;
 for(int it=0;it<N;++it,x+=9,res+=D*nc+1) {
  event p;channels[(int)(x[0]*channels.size())].sample(p,x);
  Inv s;double m=s.fill(p);double b=1./pdf(s);res[D*nc]=isfinite(b)?b:0;
  const auto&y=s.s;
  if(y[2][3]<=cuts[0]||y[0][1]<=cuts[0])continue;
  double d=y[2][3]+y[2][4]+y[3][4];
  bool pair=abs(mode)>=1&&y[2][3]<.28*d&&y[2][3]<.03*(p[2].e+p[3].e)*(p[2].e+p[3].e);
  bool triple=abs(mode)>1&&d<.12*(p[2].e+p[3].e+p[4].e)*(p[2].e+p[3].e+p[4].e);
  int count=(pair+1)*(triple+1);
  auto add=[&](const event& p,double m){
   if(!(m>cuts[0])||(mode==6&&m>1e-7))return;
   if(!isfinite(b)){++bad;return;}
   acc={};eval(p,1,4);
   double wt=b/(128*count);
   for(int c=0;c<nc&&m>cuts[c];c++)for(int k=0;k<D;++k)res[c*D+k]+=acc.d[k]*wt;
  };
  add(p,m);
  if(count>1){
   event r=p;Inv t;
   if(pair){rotate(r,2);add(r,t.fill(r));}
   if(triple){r=p;rotate(r,3);add(r,t.fill(r));
    if(pair){rotate(r,2);add(r,t.fill(r));}
   }
  }
 }
 return bad;
}
