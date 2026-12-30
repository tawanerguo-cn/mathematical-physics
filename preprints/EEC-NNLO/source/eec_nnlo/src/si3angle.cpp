// Integral of the cut x uncut interference. All momenta have Q=1.
#include <quadmath.h>
#include <vector>
#include <string>
#include <fstream>
#include <iostream>
#include <cassert>
using namespace std;
using R=__float128;
R sread(){string t;cin>>t;return strtoflt128(t.c_str(),nullptr);}
void show(R x){char t[128];quadmath_snprintf(t,128,"%.31Qg",x);cout<<t<<"\n";}
R zi,pi2= M_PIq*M_PIq;
R pw(R x,int n){R s=1;while(n-->0)s*=x;return s;}
R lsmall(R x){
  R t=-log1pq(-x),b=t*t;
  // Li_2(1-exp(-t)) with Bernoulli coefficients through B_36.
  static const R a[]={1.Q/6,-1.Q/30,1.Q/42,-1.Q/30,5.Q/66,-691.Q/2730,7.Q/6,-3617.Q/510,43867.Q/798,-174611.Q/330,854513.Q/138,-236364091.Q/2730,8553103.Q/6,-23749461029.Q/870,8615841276005.Q/14322,-7709321041217.Q/510,2577687858367.Q/6,-26315271553053477373.Q/1919190};
  R y=0;
  for(int i=17;i>=0;--i)y=(a[i]+b*y)/((2*i+2)*(2*i+3));
  return t*(1-t/4+b*y);
}
R Li(R x){ // Li2(1-x) for 0<x
  if(x>1)return -Li(1/x)-pw(logq(x),2)/2;
  if(x>=.5Q)return lsmall(1-x);
  return pi2/6-logq(x)*log1pq(-x)-lsmall(x);
}
struct Term{
 int d[7],nx=-1,ny=-1;
 R a[24][24]={};
 void read(ifstream& f){
  int n;f>>n;
  for(int&i:d)f>>i;
  while(n--){
   int i,j,k;long long u,v;f>>i>>j>>k>>u>>v;
   assert(i<24&&j<24);a[i][j]+=u*pw(zi,k)/v;
   nx=max(nx,i);ny=max(ny,j);
  }
 }
 R eval(R x,R y,R D[])const{
  if(nx<0)return 0;
  R h=0,m=1;
  for(int i=nx;i>=0;--i){
   R f=0;
   for(int j=ny;j>=0;--j)f=f*y+a[i][j];
   h=h*x+f;
  }
  for(int i=0;i<7;++i)m*=pw(D[i],d[i]);
  return h/m;
 }
}M[9][5];
R sample(R p,R r){
 R z=zi,q=(1-p)/(1-z*p),m=z*p*q,w=1-m;
 R x=p*r,y=q*r,t=1-y,u=1-x,s=m*r*r,v=(1-r)*(1-m*r);
 R D[7]={x,y,z,z-1,x*z-1,y*z-1,r*r*w*w};
 R lt=logq(t),lu=logq(u),lv=logq(v),ls=logq(s),lm=logq(m);
 R Be=-Li(v/t)-Li(v/u)-Li(1/t)-Li(1/u)+Li(v/(t*u))-pw(lt-lu,2)/2;
 R Bt=-Li(v/t)-Li(1/t)-pw(ls-lt,2)/2+(ls-lv)*ls/2;
 R Bu=-Li(v/u)-Li(1/u)-pw(ls-lu,2)/2+(ls-lv)*ls/2;
 R a=(1-r)/r,b=m*r/(1-m*r);
 R I=-(2*(Li(1/r)+Li(1/(1-m*r)))+logq(a)*logq(b)+logq(b/a)*logq(r/(1-m*r))+pi2/3)/(r*w);
 R V[]={1,lv,ls,lt,lu,Be,Bt,Bu,I};
 R h=lm*(1+m*r)/(2*r*w*(1-m*r));
 R C[]={1,log1pq(z*v/(1-z))/v,log1pq(-(1-r)*(1-p)/t)/v+h,log1pq(-(1-r)*(1-q)/u)/v+h,-lm/(r*w)};
 R sum=0;
 for(int i=0;i<9;++i)for(int j=0;j<5;++j)sum+=V[i]*C[j]*M[i][j].eval(x,y,D);
 return sum;
}
R interp(R y,R& j){
 j*=630*pw(y*(1-y),4);
 if(y>.5Q){R dummy=1;return 1-interp(1-y,dummy);}
 return pw(y,5)*(126-y*(420-y*(540-y*(315-70*y))));
}
R integr(R a,R b){
 R J=1;
 a=interp(a,J);b=interp(b,J);
 R z=zi,k=1/(1+sqrtq(1-z));
 auto H=[&](R p,R r){R q=(1-p)/(1-z*p);return pw(r,5)*pw(p*q,2)*(1-z*p*q)/(1-z*p)*sample(p,r);};
 return a*k*J*(H(k*a,1-a*b)+H(k*a*b,1-a));
}
int main(int argc,char **argv){
 ifstream f(argv[1]);zi=sread();
 for(auto&row:M)for(auto&t:row)t.read(f);
 assert(f);
 int n;cin>>n;
 if(n>0){while(n--){R p=sread(),r=sread();show(sample(p,r));}}
 else{
  n=-n;
  vector<R> x(n),w(n);
  for(int i=0;i<n;++i)x[i]=sread(),w[i]=sread();
  R a=0;for(int i=0;i<n;++i)for(int j=0;j<n;++j)a+=w[i]*w[j]*integr(x[i],x[j]);
  show(a);
  
 }
 return 0;
}
