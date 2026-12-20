// SPDX-License-Identifier: GPL-3.0-or-later
// Generated expressions use the project's BDK helicity implementation.
#include <cmath>
#include <limits>
#include <algorithm>
using R=long double;
static const R eps=std::numeric_limits<R>::epsilon(),pi=acosl(-1);
// SUPPORT
struct Master{R h,j,I,E,Br,Bu;};

inline void leptons(C a[][7],C b[][7],C*f,C*g,int ax){
  C J(0,1),P=J/sqrtl(2);
  f[5]=ax==0?J:(ax==1?C(0):P);
  f[6]=ax==1?J:(ax==0?C(0):P);
  g[5]=ax==1?J:(ax==0?C(0):-P);
  g[6]=ax==0?J:(ax==1?C(0):P);
  for(int j=5;j<=6;++j)for(int i=1;i<j;++i){
     C u=f[i]*g[j]-f[j]*g[i],v=i==5?-bar(u):bar(u);
     a[i][j]=u;a[j][i]=-u;
     b[i][j]=v;b[j][i]=-v;
  }
}

R core(const Master&M,C*f,C*g,C p12,C p13,C p14,C p23,C p24,C p34){
   C a[7][7],b[7][7]; R s[7][7];
   s[5][6]=s[6][5]=1;
   C dots[]={p12,p13,p14,p23,p24,p34};int k=0;
   for(int i=1;i<=4;++i)for(int j=i+1;j<=4;++j){
      C x=dots[k++],y=-bar(x);
      a[i][j]=x;a[j][i]=-x;b[i][j]=y;b[j][i]=-y;
      s[i][j]=s[j][i]=sq(x.x)+sq(x.y);
   }
// INTERFERENCE
   R val=0;
   for(int j=0;j<4;++j){
      C fz=2*FF[2][j]-FF[0][j]+FF[1][j],tz=2*TT[2][j]-TT[0][j]+TT[1][j];
      val+=(FF[0][j]*bar(TT[0][j])+FF[1][j]*bar(TT[1][j])+.5L*fz*bar(tz)).x;
   }
   return val/8;
}

Master scalar(R h,R j,R v,R e,R H){
   R D=sqrtl(sq(h-j)+4*H);
   R a=(h+j+D)/2,b=v/a;
   R q=e/(1-b);
   R I=-(2*(Li(q)-Li(1-b))+logl(v)*logl(q/(1-b)))/D;
   auto F=[&](R t){return -Li(v/t)-Li(1/t);};
   R f=F(h),g=F(j);
   auto hard=[&](R t,R F){return F-sq(logl(e/t))/2+logl(e/v)*logl(e)/2+((e-v-1)/2+v/t)*I;};
   return {h,j,I,f+g+Li(v/(h*j))-sq(logl(h/j))/2,hard(h,f),hard(j,g)};
}

struct Rule{
 R F[8],lo,hi;
 Rule(R a,R b,R c,R d,R e,R f,R g,R h,R i,R j,R k,R l){
   F[0]=F[1]=F[2]=sqrtl(b/a);F[3]=sqrtl(d/c);F[4]=sqrtl(f/e);
   F[5]=sqrtl(h/g);F[6]=sqrtl(j/i);F[7]=sqrtl(l/k);
   lo=1.e10L;hi=0;
   for(R t:F){lo=std::min(lo,t);hi=std::max(hi,t);}
 }
 void get(int j,R& c,R& s,R& weight) const{
   R target=pi*(j+.5L),q0=tanl(target/8),left=q0/hi,right=q0/lo;
   R u=fminl(right,fmaxl(left,q0));
   R inv=0;
   for(int k=0;k<80;++k){
      R H=-target;inv=0;
      for(R p:F){H+=atanl(u*p);inv+=p/(1+sq(u*p));}
      R dx=H/inv;
      if(fabsl(dx)<20*eps*u || fabsl(H)<4*eps)break;
      if(H>0)right=u;else left=u;
      R v=u-dx;
      if(v==u)break;
      u=(v>left && v<right)?v:sqrtl(left*right);
   }
   R r=1/(1+u*u);
   s=2*u*r;c=(1-u)*(1+u)*r;weight=2*r/inv;
 }
};
void solve(R A,R B,R r,R l,double* ans,R d,R rem,R a0,R b_0){
   R S=sqrtl(l),T=l+r*A;
   R y=(rem)/r,v=l*d/(r*T),e=A*(rem)/T;
   R h=(rem+d)*l/(r*T),j=B/r,H=l*A*(rem)/(r*r*T);
   Master M=scalar(h,j,v,e,H);
   R L0=sq(1+A)+d*T/r,L1=sq(a0)+d*T/r;
   R b0=sq(r-l),b1=sq(r+l);
   R a=l*d*(rem)/(r*r),b=A*d/(r*r*T);
   R q1=A*sq(b_0)/B+d*(rem)/(B*r);
   Rule R0(L0,L1,b0,b1,sq(1+A),sq(a0),sq(1+B),sq(b_0),
           a+b*b0+e*L0,a+b*b1+e*L1,q1+4*A,q1);
   R out=0,absolute=0,minW=1;
   C f[7],g[7];
   f[3]=sqrtl(y);g[3]=0;
   f[4]=S*sqrtl(A/(r*T));g[4]=sqrtl(A*r/T);
   for(int i=0;i<4;++i){
      R u,w,W;
      R0.get(i,u,w,W);
      R plus=u>0?1+u:sq(w)/(1-u),minus=u<0?1-u:sq(w)/(1+u);
      R L=L1+2*A*plus;
      R x=d*(1+l)/(r*L);
      C Z(u,w);
      f[1]=sqrtl(d/(r*L));g[1]=f[1]*Z*S;
      f[2]=C(A*b_0+l*d/r-(A*B+l*d/r)*plus,(A*B+l*d/r)*w)/sqrtl(T*L);
      C qa=C(-a0+A*plus,-A*w),qb=C(-b_0+B*plus,-B*w);
      g[2]=S*qa/sqrtl(T*L);
      R val=core(M,f,g,sqrtl(v),-sqrtl(a/L)*Z,sqrtl(b/L)*C(r-l+l*minus,-l*w),-sqrtl(l*y/(T*L))*qa,-sqrtl(A/(r*L))*qb,sqrtl(e));
      R m=W*x*x*x*y/v*val;
      out+=m;absolute+=fabsl(m);minW=std::min(minW,W);
   }
   ans[0]=out;
   ans[1]=4*A*l*l*(rem)/(r*r*r*T*T*T)*out;
   ans[2]=absolute;
   ans[3]=minW;
}
extern "C" void qg(int n,double z,const double* p,double* ans){
   R l=(R)z/(1-(R)z);
   for(int i=0;i<n;++i,p+=3,ans+=4)solve(p[0],p[1],p[2],l,ans,p[1]-p[0],p[2]-p[1],p[0]-1,p[1]-1);
}


extern "C" void qgstable(int n,double z,const double* p,double* ans){
   R l=(R)z/(1-(R)z);
   for(int i=0;i<n;++i,p+=7,ans+=4)solve(p[0],p[1],p[2],l,ans,p[3],p[4],p[5],p[6]);
}
