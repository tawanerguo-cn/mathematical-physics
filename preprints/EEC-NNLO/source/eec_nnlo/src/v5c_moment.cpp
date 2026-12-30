// Sequential inverse dipoles based on v5d5.cpp. First C-parameter moment.
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <algorithm>
#include <array>
using namespace std;
#if EXTENDED
using Real=long double;
#else
using Real=double;
#endif
constexpr int W=10;
struct V { Real x,y,z,e;
 V operator+(const V& p)const{return {x+p.x,y+p.y,z+p.z,e+p.e};}
 V operator-(const V& p)const{return {x-p.x,y-p.y,z-p.z,e-p.e};}
 V operator*(Real s)const{return {s*x,s*y,s*z,s*e};}
 V cross(const V& p)const{return {y*p.z-z*p.y,z*p.x-x*p.z,x*p.y-y*p.x,0};}
 Real dot3(const V& p)const{return x*p.x+y*p.y+z*p.z;}
 Real norm2()const{return dot3(*this);}
 V unit()const{return (*this)*(1/sqrt(norm2()));}
};
using event=array<V,5>;
struct Inv {Real s[5][5];
 Real fill(const event&p,int n){Real m=2.; for(int i=0;i<n;++i){s[i][i]=0; for(int j=0;j<i;j++){
  Real z=(p[i]*(1/p[i].e)-p[j]*(1/p[j].e)).norm2()*p[i].e*p[j].e;
  m=min(m,z);s[i][j]=s[j][i]=z;
 }} return m;}
};
struct Step {int i,j,k;
 void emit(event&p,Real u,Real v,Real w,int a) const {
  V I=p[i],K=p[k],ni=I*(1/I.e),nk=K*(1/K.e);
  Real y=u*u,z=v*v; if(a==3)y*=u,z*=v;
  Real sh2=.25*(ni-nk).norm2(),ch2=.25*(ni+nk).norm2(),S=4*I.e*K.e*sh2;
  V t1,t2;
  if(ch2<1e-28){t1={1,0,0,0}; t2={0,1,0,0};}
  else{ t1=ni.cross(nk).unit();t2=(ni+nk)*(.5/sqrt(ch2*sh2));t2.e=sqrt(ch2/sh2); }
  V T=(t1*cos(2*M_PI*w)+t2*sin(2*M_PI*w))*sqrt(y*z*(1-z)*S);
  p[i]=I*(1-z)+K*(z*y)+T; p[j]=I*z+K*((1-z)*y)-T;p[k]=K*(1-y);
 }
 Real density(Inv &f,int a, int l=-1,int m=-1)const{
  auto&s=f.s; Real A=s[i][j],B=s[j][k],C=s[i][k],U=B+C,S=A+U;
  Real yz=A*B/(S*U);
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
#include <vector>
extern "C" void calc_(int*,V*,Real*);
struct History {
  Step a,b,c;
  int sp, l,m;
  History(Step first,Step second,Step third):a(first),b(second),c(third) {
    sp=-1; l=m=-1;
    for(int i:{0,1,a.j})if(i!=b.i&&i!=b.k)sp=i;
    for(int i:{0,1,a.j,b.j})if(i!=c.i&&i!=c.k){if(l==-1)l=i;else m=i;}
  }
  void emit(int n,event&p,const double*x)const{
    p[0]={0,0,.5,.5};p[1]={0,0,-.5,.5};
    a.emit(p,x[1],x[2],0,2);b.emit(p,x[3],x[4],x[5],2);
    if(n==5)c.emit(p,x[6],x[7],x[8],2);
  }
  Real density(int n, Inv s)const{
    Real f=1;
    if(n==5)f=c.density(s,2,l,m);
    f*=b.density(s,2,sp);
    return f*a.density(s,2);
  }
};
static vector<History> histories(int n) {
  vector<History> r;
  for(int g=2;g<n;++g)for(int h=2;h<n;++h)if(g!=h){
    int k=n==5?9-g-h:-1;
    for(int i:{0,1})for(int j:{0,1}) {
      Step a={i,g,1-i},b={j,h,1-j};
      if(n==4)r.emplace_back(a,b,Step{-1,-1,-1});
      else{
        for(int t:{0,1})r.emplace_back(a,b,Step{t,k,1-t});
        if(k==4)for(int t:{2,3})r.emplace_back(a,b,Step{t,k,5-t});
      }
    }
  }
  return r;
}
// Generate the reduced 1+(234) system directly, then apply inverse DAK.
// Legs 0,1,2,3 carry the orientation of C40(1,2,3,4).
struct DAK {
 int i,k;
 static void map(Real u,Real v,Real w,Real &a,Real &b,Real &c){
   b=v/(u+v);
   Real rho=sqrt(1+4*b*(1-b)*u*v/w);
   a=.5*(1+rho+v*(1+rho-2*b)/(u+w));
   c=.5*(1-rho+u*(1-rho-2*b)/(v+w));
 }
 void emit(event&p,const double*x)const{
   Real t=1e-9+(1-1e-9)*x[1]*x[1],A=x[2]*x[2],G=(1-A)*x[3]*x[3];
   Real c=2*x[4]-1,s=sqrt(1-c*c),z=A/((1-G)*(A+G)),C=1-2*z,U=2*sqrt(z*(1-z));
   V n2={s,0,c,1},e1={c,0,-s,0},e2={0,1,0,0};
   V n3=n2*C+(e1*cos(2*M_PI*x[5])+e2*sin(2*M_PI*x[5]))*U;n3.e=1;
   auto boost=[&](V q){
      return V{q.x*sqrt(t),q.y*sqrt(t),((1+t)*q.z-(1-t)*q.e)/2,((1+t)*q.e-(1-t)*q.z)/2};
   };
   p[0]={0,0,(1-t)/2,(1-t)/2};
   V v2=n2*((1-G)/2),v3=n3*((A+G)/2);
   p[1]=boost(v2);p[2]=boost(v3);p[3]=boost(V{0,0,0,1}-v2-v3);
   V I=p[i],K=p[k],ni=I*(1/I.e),nk=K*(1/K.e);
   Real sh=.25*(ni-nk).norm2(),ch=.25*(ni+nk).norm2(),S=4*I.e*K.e*sh;
   V t1=ni.cross(nk).unit(),t2=(ni+nk)*(.5/sqrt(ch*sh));t2.e=sqrt(ch/sh);
   Real u=x[6]*x[6],v=(1-u)*x[7]*x[7],w=1-u-v,a,b,d;
   map(u,v,w,a,b,d);
   Real si=b*u+d*w,ri=u+w-si,sj=a*u+d*v,rj=u+v-sj;
   V perp=(t1*cos(2*M_PI*x[8])+t2*sin(2*M_PI*x[8]))*sqrt(S*sj*rj);
   p[4]=I*rj+K*sj+perp;
   p[i]=I*ri+K*si-perp*((b-d)/(a-d));
   p[k]=I+K-p[i]-p[4];
 }
 Real density(Inv f)const{
   auto &s=f.s;
   Real S=s[i][4]+s[k][4]+s[i][k],u=s[i][4]/S,v=s[k][4]/S,w=s[i][k]/S,a,b,c;
   map(u,v,w,a,b,c);
   for(int r=0;r<4;++r)if(r!=i&&r!=k){
     Real g=s[i][r],h=s[4][r],l=s[k][r];
     s[i][r]=s[r][i]=a*g+b*h+c*l;
     s[k][r]=s[r][k]=(1-a)*g+(1-b)*h+(1-c)*l;
   }
   s[i][k]=s[k][i]=S;
   Real t=s[1][2]+s[1][3]+s[2][3],A=s[1][2]/t,G=s[2][3]/t;
   if(t<=1e-9)return 0;
   return 1/(32*S*sqrt(u*v*(1-u)*A*G*(1-A)*(t-1e-9)*(1-1e-9))*t*(1-t));
 }
};
static const DAK maps[]={{0,1},{0,2},{0,3},{1,2},{1,3},{2,3}};
extern "C" int scan(int n,int count,double cut,double *x,double *out){
  bool mixed=n==15; if(mixed)n=5;
  auto r=histories(n);int bad=0;
  for(int z=0;z<count;z++,x+=n==4?6:9,out+=W){
    event p={};Inv s={};
    Real h=x[0];
    if(mixed&&h<.375)maps[int(h*16)].emit(p,x);
    else {if(mixed)h=(h-.375)/.625;r[int(h*r.size())].emit(n,p,x);}
    Real m=s.fill(p,n);
    Real inv=0;for(const auto &h:r)inv+=h.density(n,s);
    inv/=r.size();
    if(mixed){inv*=.625;for(auto &a:maps)inv+=a.density(s)/16;}
    Real jac=1/inv;
    out[0]=jac;out[1]=m;
    if(!(m>cut))continue;
    Real f[6]={};
    calc_(&n,p.data(),f);
    Real g=f[0]-f[1]-f[2],q=n==4?f[3]:f[3]-f[4]-f[5];
    out[2]=jac*g;out[3]=jac*q;
    for(int i=0;i<6;i++)out[4+i]=jac*f[i];
    if(!isfinite(jac*(q+g)))bad++;
  }
  return bad;
}
