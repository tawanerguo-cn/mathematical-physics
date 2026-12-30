// SPDX-License-Identifier: GPL-3.0-or-later
// Unpolarized vector singlet, Born normalization, separately observed cuts.
// Generated helicity expressions in amps.hpp reproduce the pinned MCFM Wbb input
// and singlet_box.py. Uses the independently generated 5-parton Wick kernel.
#include <cmath>
#include <algorithm>
#include "angles.hpp"

struct C{
 R x,y;
 C(R a=0,R b=0):x(a),y(b){}
 C operator-()const{return C(-x,-y);}
};
C operator+(C a,C b){return C(a.x+b.x,a.y+b.y);}
C operator-(C a,C b){return C(a.x-b.x,a.y-b.y);}
C operator*(C a,C b){return C(a.x*b.x-a.y*b.y,a.x*b.y+a.y*b.x);}
C operator/(C a,C b){R u=1/(b.x*b.x+b.y*b.y);return C((a.x*b.x+a.y*b.y)*u,(a.y*b.x-a.x*b.y)*u);}
#ifdef SPEED_KERNEL
C operator*(C a,R b){return C(a.x*b,a.y*b);}
C operator*(R a,C b){return C(a*b.x,a*b.y);}
C operator/(C a,R b){return C(a.x/b,a.y/b);}
#endif
C bar(C a){return C(a.x,-a.y);}

struct Grid{R s[7][7]; C a[6][7][7],b[6][7][7];};
inline R sq(R x){return x*x;}
R small(R x){
 R t=-log1pl(-x),b=t*t;
 static const R a[]={1.L/6,-1.L/30,1.L/42,-1.L/30,5.L/66,-691.L/2730,7.L/6,-3617.L/510,43867.L/798,-174611.L/330,854513.L/138,-236364091.L/2730};
 R y=0;for(int i=11;i>=0;--i)y=(a[i]+b*y)/((2*i+2)*(2*i+3));
 return t*(1-t/4+b*y);
}
R Li(R x){
 if(x>1)return -Li(1/x)-sq(logl(x))/2;
 if(x>=.5L)return small(1-x);
 return pi*pi/6-logl(x)*log1pl(-x)-small(x);
}
R L0(R x){return x==1?-1:logl(x)/(1-x);}
R L1(R x){
 R u=1-x;
 if(fabsl(u)<.001L)return -.5L-u*(1.L/3+u*(1.L/4+u*(1.L/5+u*(1.L/6+u/7))));
 return (L0(x)+1)/u;
}
R triangle(R a,R b,R S){
 R x=a/S,y=b/S,h=sqrtl(sq(1-x-y)-4*x*y),k=2/(1-x-y+h),u=x*k,v=y*k;
 return -(2*(Li(1+u)+Li(1+v))+logl(u)*logl(v)+logl(y/x)*(log1pl(v)-log1pl(u))+pi*pi/3)/(h*S);
}
R easy(R s,R t,R v,R w){return -Li(v/s)-Li(v/t)-Li(w/s)-Li(w/t)+Li(v*w/(s*t))-sq(logl(s/t))/2;}
R hard(R s,R t,R v,R w,R I){return -Li(v/t)-Li(w/t)-sq(logl(s/t))/2+logl(s/v)*logl(s/w)/2+((s-v-w)/2+v*w/t)*I;}
#include "amps.hpp"

void spin(R E,V n,C& a,C& b){
 R w=sqrtl(E*(1+fabsl(n.z)));
 if(n.z>=0){a=w;b=C(E*n.x/w,E*n.y/w);}
 else{b=w;a=C(E*n.x/w,-E*n.y/w);}
}
void fill(Grid& g,const double *p){
 C u[7],v[7];
 for(int i=1;i<=4;i++,p+=4){
  R E=p[0];
  V n={p[1]/E,p[2]/E,p[3]/E};
  spin(E,n*(1/sqrtl(n.sq())),u[i],v[i]);
 }
 for(int h=0;h<6;h++){
  V n=h%3==0?ex:h%3==1?V{0,1,0}:ez;
  n=n*(h<3?1:-1);
  spin(.5L,n,u[5],v[5]);spin(.5L,n*(-1),u[6],v[6]);
  for(int i=1;i<=6;i++)for(int j=1;j<=6;j++){
   C a=u[i]*v[j]-u[j]*v[i],b=-bar(a);
   if(i>=5){a=a*C(0,1);b=b*C(0,1);}
   if(j>=5){a=a*C(0,1);b=b*C(0,1);}
   g.a[h][i][j]=a;g.b[h][i][j]=b;g.s[i][j]=-(a*b).x;
  }
 }
}
R Gsoft(const Grid& g,const int *p){
 auto s=[&](int i,int j){return g.s[p[i]][p[j]];};
 R G=born(s(1,2),s(1,3),s(1,4),s(2,3),s(2,4),s(3,4)),P=g.s[3][4];
 auto w=[&](int k){
  int i=p[k];
  return i>=3?P:g.s[i][3]+g.s[i][4];
 };
 auto f=[&](int i,int j){
  R a=s(i,j),Z=a*P/(w(i)*w(j));
  return sq(logl(a))-sq(logl(Z))-2*Li(Z)-2*logl(a)*logl(P);
 };
 return G*(f(1,3)+f(2,4)-f(1,4)-f(2,3))/32;
}
R fullloop(const Grid& g,const int *p){
 static const int ord[][4]={{1,4,3,2},{2,4,3,1},{1,3,4,2},{2,3,4,1},{3,2,1,4},{3,1,2,4},{4,2,1,3},{4,1,2,3}};
 R s=0;
 for(auto& a:ord){
  int q[]={0,p[a[0]],p[a[1]],p[a[2]],p[a[3]],5,6};
  s+=ff(g,q);
 }
 return s/64;
}
extern "C" void four_batch(int n,const double *p,double *res){
 static const int i[]={0,1,2,3,4,5,6},m[]={0,1,3,2,4,5,6},h[]={0,3,4,1,2,5,6};
 for(int k=0;k<n;k++,p+=16,res+=7){
  Grid g;
  fill(g,p);
  res[0]=box(g,i)/16;res[1]=box(g,m)/4;res[2]=box(g,h)/16;
  res[3]=fullloop(g,i)*2;res[4]=fullloop(g,m)*4;
  res[5]=Gsoft(g,i)*2;res[6]=Gsoft(g,m)*4;
 }
}


