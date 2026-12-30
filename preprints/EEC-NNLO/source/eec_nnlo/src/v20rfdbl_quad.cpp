// Taylor jets for b^2 times the (x +/- y)/T weighted parallel scalar. No differentiation by real differences.
#include <cmath>
#include <cstdio>
#include <iostream>
#include <vector>
using namespace std;
using R=long double;
constexpr int nco=66;
struct J{
 R a,b,c,d;
 J(R q=0,R w=0,R x=0,R y=0):a(q),b(w),c(x),d(y){}
 J operator+(J t)const{return {a+t.a,b+t.b,c+t.c,d+t.d};}
 J operator-(J t)const{return {a-t.a,b-t.b,c-t.c,d-t.d};}
 J operator*(J t)const{return {a*t.a,a*t.b+b*t.a,a*t.c+b*t.b+c*t.a,a*t.d+b*t.c+c*t.b+d*t.a};}
 J operator*(R t)const{return {a*t,b*t,c*t,d*t};}
};
J readj(){R a,b,c,d;cin>>a>>b>>c>>d;return {a,b,c,d};}
inline J gen(R L){return {1,L,L*L/2,L*L*L/6};}
struct H2{
 R f[3][nco][5];int sig;
 void init(int s){sig=s;for(auto& g:f)for(auto& v:g)for(R &i:v)cin>>i;}
 inline J poly(int k,R z,R &p)const{
  J G; p=0;
  for(int j=nco-1;j>=0;--j){
   auto &a=f[k][j];G=G*z+J(a[1],a[2],a[3],a[4]);
   p=p*z+a[0];
  }
  return G;
 }
 inline J ev(R z)const{
  R g,p;
  if(z>.5L)return poly(0,1-z,p);
  auto A=poly(1,z,g),B=poly(2,z,p);
  const R L=(sig ? 7 : 4)*logl(z);
  auto K=B*gen(L)+J(L,L*L/2,L*L*L/6,L*L*L*L/24)*p;
  return A+K*(sig?z*z*z*z:1.L);
 }
} mass,extra,avg;
struct point{R x,w;};
vector<point> grid(){
 int n;cin>>n;vector<point> v(n);
 for(auto &z:v)cin>>z.x>>z.w;return v;
}
int main(int argc,char **argv){
 const bool sumtop=(argc>1 && string(argv[1])=="sumtop");
 ios::sync_with_stdio(false);
 mass.init(0);extra.init(0);avg.init(4);
 const J pref=readj(),is=J(1,-2,4,-8)*.25L;
 auto q=grid(),p=grid(),c=grid(),h=grid();
 J total;
 for(auto Q:q)for(auto U:p){
  const R P=powl(Q.x,1-2*U.x),e=P*Q.x,L=-logl(Q.x);
  const J W=gen(2*logl((1+P)*(1+Q.x)))*(4*P*L*Q.w*U.w/((1+P)*(1+Q.x)));
  for(auto X:c){
   const R x=X.x,D=x*(P-Q.x),B=1+x*Q.x,A=x*(1-e)/(1-x*e);
   auto wc=gen(2*logl(x)+6*logl(1-x)-2*logl(1-x*e))*(X.w*x*powl(1-x,5));
   auto F=[&](R t){
    auto prim=[&](R l){
     R r=l+D*t;
     return avg.ev(l/r)*gen(-7*logl(l)-logl(r))*(1/(l*l*l*l));
    };
    J power;
    if(D<.0001L*B){
     const R m=B+D/2;
     J var=J((1-t)*(1-t)/12)+J(1,-2,4,-8)*(t*t/4);
     power=gen(-8*logl(m))*(J(1)+J(15,44,32)*var*(D*D/(m*m)))*((1-t)/(m*m*m*m*m));
    }else power=(prim(B)-prim(B+D*(1-t)))*is*(1/D);
    const R r=1-A*t;
    R z=x*(1-t)/r;
    J first=sumtop?mass.ev(z):J(4.L/5,16.L/25,-96.L/125,576.L/625)*extra.ev(z)-mass.ev(z);
    return power*first*gen(-logl(r))*(1/r);
   };
   J f=F(0),u;
   for(auto H:h){
    R L=2*logl(H.x);
    u=u+(F(H.x)-f)*J(0,1,L,L*L/2)*(H.w*2/H.x);
   }
   total=total+W*wc*(u+f);
  }
 }
 total=total*pref;
 cout.precision(22);
 cout<<total.a<<" "<<total.b<<" "<<total.c<<" "<<total.d<<"\n";
}

