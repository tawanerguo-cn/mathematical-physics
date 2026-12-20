// Matched D4. Two independent analytic regulators, A, and B+L.
#include "v5d4.hpp"
using V=std::array<T,4>;
V operator+(V a,V b){for(int i=0;i<4;i++)a[i]+=b[i];return a;}
V operator-(V a,V b){for(int i=0;i<4;i++)a[i]-=b[i];return a;}
V operator*(V a,T b){for(auto &x:a)x*=b;return a;}
V taylor(T a,T b,T c,T l){return {a,b+l*a,c+l*(b+l*a/2),l*(c+l*(b/2+l*a/6))};}
struct Row {
 V corner={},bx={},by={},bulk={}; // bulk={K,Kx,Ky,0}
};
constexpr T C0=-7.L/3,C1=2.L/3;
struct Pnt {T s; int X,Y;};
template<class F> void sample(int s,T X,T Y,T beta,T r,F channel){
 auto [g,a,b,u,h,v,k,m,P,Q,L,w,arg]=geometry(s,X,Y,beta,r);
 int sx=s<5,sy=s>=4;
 auto orient=[&](T bb,T cc,T dd,T ee,T U,T V,int i,int j){
   Pnt G{g,0,0},B{bb,sx,i},C{cc,0,0},D{dd,sx,j},E{ee,0,0},M{m,sx,sy};
   channel(G,B,C,D,E,M,P,w);
   channel(M,B,D,C,E,G,P,w);
   channel(B,G,C,D,M,E,U,w);
   channel(E,G,D,C,M,B,U,w);
   channel(C,G,B,E,M,D,V,w);
   channel(D,G,E,B,M,C,V,w);
 };
 orient(a*u,a*h,b*v,b*k,Q,L,1-sy,0);
 orient(a*v,a*k,b*u,b*h,L,Q,0,1-sy);
}
Row Ar(int s,T X,T Y,T beta,T r,T lx,T ly,bool bulk=false){
 Row R;
 sample(s,X,Y,beta,r,[&](Pnt a,Pnt b,Pnt c,Pnt d,Pnt e,Pnt f,T K,T w){
  auto term=[&](Pnt b,Pnt c,Pnt d,Pnt e){
    T A,B,H;
    tree(a.s,b.s,c.s,d.s,e.s,f.s,K,A,B,H);
    if (bulk){R.bulk[0]+=w*A*(C0+C1*logl(f.s))/8;return;}
    T p=SD(b.s,c.s,f.s),q=SD(e.s,d.s,f.s);
    auto hit=[&](Pnt x,T wt){
      int t=2*f.X,u=2*f.Y,P=t+2*x.X,Q=u+2*x.Y;
      T l=f.s/(f.X?X*X:1)/(f.Y?Y*Y:1),h=C0+C1*logl(l),k=logl(l*(x.s/(x.X?X*X:1)/(x.Y?Y*Y:1)));
      T m=C1*t,n=C1*u;
      R.bulk=R.bulk+V{h,m,n,0}*wt;
      if(P&&Q)R.corner=R.corner+taylor(-m/P-n/Q,h,0,k)*(wt/(P*Q));
      if(P)R.bx=R.bx+taylor(0,-m/P,h+n*ly,k+Q*ly)*(wt/P);
      if(Q)R.by=R.by+taylor(0,-n/Q,h+m*lx,k+P*lx)*(wt/Q);
    };
    hit(b,w*A*p/(8*(p+q)));hit(e,w*A*q/(8*(p+q)));
  };
  term(b,c,d,e);term(c,b,e,d);
 });
 return R;
}
V solveA(int n,int d){
 V R={};auto g=grid(n,d),u=grid(n,3),a=grid(n,4);
 for(int s=0;s<6;s++)for(auto r:a)for(auto b:u){
   T h=r.w*b.w;
   Row O=Ar(s,tiny,tiny,b.x,r.x,0,0);
   R=R+O.corner*h;
   std::vector<V> A,B;
   for(auto p:g){
     T l=logl(p.x);
     auto U=Ar(s,tiny,p.x,b.x,r.x,0,l),W=Ar(s,p.x,tiny,b.x,r.x,l,0),Z=Ar(s,tiny,tiny,b.x,r.x,l,l);
     R=R+(U.bx-Z.bx+W.by-Z.by)*(h*p.w/p.x);
     A.push_back(W.bulk);B.push_back(U.bulk);
   }
   for(int i=0;i<n;i++)for(int j=0;j<n;j++){
     auto x=g[i],y=g[j];
     auto Q=Ar(s,x.x,y.x,b.x,r.x,0,0,true).bulk-A[i]-B[j]+O.bulk;
     R[3]+=h*x.w*y.w/(x.x*y.x)*(Q[0]+logl(x.x)*Q[1]+logl(y.x)*Q[2]);
   }
 }
 return R;
}
// Return boundary model and remainder for one unresolved quark pair.
V Br(int s,T X,T Y,T beta,T r,bool boundary){
 V R={};int ctr=0;
 sample(s,X,Y,beta,r,[&](Pnt A,Pnt B,Pnt C,Pnt D,Pnt E,Pnt F,T K,T w){
  if(!F.Y&&boundary)return;
  T a=A.s,b=B.s,c=C.s,d=D.s,e=E.s,f=F.s;
  T G,M,H,G1,M1,H1;
  tree(a,b,c,d,e,f,K,G,M,H);tree(a,c,b,e,d,f,K,G1,M1,H1);
  T V=(uc(a,b,c,d,e,f)+uc(a,d,e,b,c,f)+uc(a,c,b,e,d,f)+uc(a,e,d,c,b,f))/64;
  T val=w*(V+(H+H1)/2+M*(19.L/2+31.L/9-2.L/3*logl(f)-.75L*logl(b*c*d*e)))/4;
  if(!std::isfinite(val)){fprintf(stderr,"nonfinite %d %.8Lg %.8Lg %.8Lg %.8Lg\n",s,X,Y,beta,r);exit(2);}
  if(F.Y){R[2+ctr++]=val;}else R[1]+=val;
 });
 return R;
}
V solveB(int n,int d,T delta){
 V R={};auto g=grid(n,d),u=grid(n,2),a=grid(n,2);
 for(int s=0;s<6;s++)for(auto r:a)for(auto b:u)for(auto x:g){
   T h=r.w*b.w*x.w/x.x;
   V samples[6]; T t=delta,l=logl(2.L);
   for(auto &v:samples){v=Br(s,x.x,t,b.x,r.x,true);t/=2;}
   // annihilate Y, Y log Y, Y², Y² log Y by normalized shifts, leaving linear log model.
   T L[2]={};int ctr=0;
   sample(s,x.x,tiny,b.x,r.x,[&](Pnt,Pnt,Pnt,Pnt,Pnt,Pnt f,T,T){if(f.Y)L[ctr++]=logl(f.s/sq(tiny));});
   for(int j=0;j<4;j++){
     T k=(j<2?2:4);
     for(int i=0;i<5-j;i++)samples[i]=(samples[i+1]*k-samples[i])*(1/(k-1));
   }
   T M=0,C=0;for(int j=0;j<2;j++){
   T m=(samples[0][2+j]-samples[1][2+j])/l;
   T c=samples[0][2+j]-m*(logl(delta)-20*l/3); // shift 2*2/(2-1)+2*4/(4-1) = 20/3
   R=R+taylor(0,-m/4,c/2,L[j])*h;M+=m;C+=c;}
   for(auto y:g){
     auto val=Br(s,x.x,y.x,b.x,r.x,false);
     R[3]+=h*y.w/y.x*(val[1]+val[2]+val[3]-C-M*logl(y.x));
   }
 }
 return R;
}
int main(int argc,char **argv){
 if(argc<4)return 1;
 z=strtold(argv[1],nullptr);int n=atoi(argv[2]),mode=atoi(argv[3]);
 int d=argc>4?atoi(argv[4]):(mode==0?-3:-2);
 T delta=argc>5?strtold(argv[5],nullptr):.002L;
 if(argc>6)tiny=strtold(argv[6],nullptr);
 t0=sqrtl(z)/(1+sqrtl(1-z));eta=(1+t0)/2;
 auto R=mode==0?solveA(n,d):solveB(n,d,delta);
 for(T v:R)printf(" %.18Lg",v);puts("");
}
