// Fixed-z D4. Reuse the physical kernels and the A sector of v5.
#include "rv.inc"
struct Linear {T c,m;};
Linear limit(T a,T u,T v,T t,T tc,T D){
  // f*K_B = c+m*log f. D=lim (x-y)^2/f, x=b/(b+c), y=d/(d+e).
  T p=t*tc,P=t*t+tc*tc,U=logl(u),V=logl(v),l=logl(p),q=logl(t)*logl(tc);
  T s=li(1-u)+li(1-v)+U*V;
  T Born=(sq(u)+sq(v)+2*a)/(u*v);
  T loop=(a/(a+u)+a/(a+v)+(a+v)/u+(a+u)/v)/2;
  auto piece=[&](T b,T c){return logl(b)*(b/(a+c)+(.5L*(4*a*a+2*a*b+4*a*c+b*c))/sq(a+c));};
  loop+=piece(u,v)+piece(v,u)-Born*(s-pi*pi/6+5.L/3*(U+V));
  T C=-Born/3+P*(loop+Born*(5.5L-11.L/12*(U+V)-pi*pi/6+q-1.5L*l+40.L/9+(l+13.L/6)*(U+V)/2));
  T M=-Born*P*(l+13.L/6);
  T amp=2*s-(U+V)*l-2*q+6-(u+v)/2-1/(3*p)-2*(19.L/2+31.L/9-1.5L*(U+V+l));
  T dev=D-2*a*p/(u*v);
  return {C+amp*dev,M+(13.L/3+2*l)*dev};
}
struct Edge {T c,m,L;};
std::array<Edge,2> edge(int s,T X,T beta,T r){
  // Values at Y=0 with every explicit Y^k removed. No small argument.
  T t=t0*(s==5?1:X),m0=4*(1-z)/z*sq(t);
  T m=s<4?m0/sq(1-t*t):0;
  T disc=sqrtl(sq(1-r)+4*r*(1-z+z*m));
  T x=2*(1-m)/(1+r+disc),y=x*r,g=z*x*y,A=x-g,B=y-g;
  T pre=2*sq(x*y)*x*X/(pi*disc);
  auto term=[](T a,T b,T c,T d,T e,T f,T K,T w){
    T u=b+c,v=d+e;
    auto [C0,M]=limit(a,u,v,b/u,c/u,sq(K/(u*v))/f);
    T L=logl(f);
    return Edge{w/(4*f)*(C0+M*L),w/(2*f)*M,L};
  };
  if(s<4){
    T slope=(s&2)?eta-t0:-t0;
    T dR=X*slope*((s&1)?beta:1),phi=(s&1)?1:beta;
    T u=(sq(dR)+sq(2*t*phi))/sq(1+t*t);
    T v=sq(2*t/(1+t*t)),k=sq((1-t*t)/(1+t*t));
    T K=-4*A*B*dR*t*(1-t*t)/(sq(1+t*t)*(1+t*t));
    T w=pre*2*m*(1+t*t)/(t*(1-t*t))*(t0*X*fabsl(slope))*4*t/sq(1+t*t);
    return {term(B*k,g,B*v,A,m,A*u,K,w),term(A*k,g,A*v,B,m,B*u,K,w)};
  }
  T R=s==4?eta*X:eta+(1-eta)*X;
  T J=s==4?t0*eta*X:t0*(1-eta);
  T u=sq(R)/(1+sq(R)),v=1/(1+sq(R));
  T K=-4*A*B*R*t*(1-sq(beta))/((1+sq(beta))*(1+sq(R)));
  T w=pre*2*m0/t*J*4*R/sq(1+sq(R))/(1+sq(beta));
  Edge E=term(g,A*u,A*v,B*u,B*v,m0,K,w);
  return {E,E};
}
std::vector<Point> rule(int n,int d,T q=1){
  auto g=grid(n,d>10?d-10:d);
  for(auto &p:g){
    if(d>10)std::swap(p.x,p.y);
    auto b=p.x+q*p.y;
    p.x/=b;p.y*=q/b;p.w*=q/sq(b);
  }
  return g;
}
V Anew(int n,int d,int na,int nb,int dr,int db,T q,bool pole_only=false){
 V R={};auto g=rule(n,d,q),u=rule(nb,db),a=rule(na,dr);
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
   if(pole_only)continue;
   for(int i=0;i<n;i++)for(int j=0;j<n;j++){
     auto x=g[i],y=g[j];
     auto Q=Ar(s,x.x,y.x,b.x,r.x,0,0,true).bulk-A[i]-B[j]+O.bulk;
     R[3]+=h*x.w*y.w/(x.x*y.x)*(Q[0]+logl(x.x)*Q[1]+logl(y.x)*Q[2]);
   }
 }
 return R;
}
V Bnew(int n,int d,int na,int nb,int dr,int db,T q,bool pole_only=false){
 V R={};auto g=rule(n,d,q),u=rule(nb,db),a=rule(na,dr);
 for(int s=0;s<6;s++)for(auto r:a)for(auto b:u)for(auto x:g){
   T h=r.w*b.w*x.w/x.x;
   T M=0,C=0;
   for(auto [c,m,L]:edge(s,x.x,b.x,r.x)){
     R=R+taylor(0,-m/4,c/2,L)*h;M+=m;C+=c;
   }
   if(pole_only)continue;
   for(auto y:g){
     auto val=Br(s,x.x,y.x,b.x,r.x,false);
     R[3]+=h*y.w/y.x*(val[1]+val[2]+val[3]-C-M*logl(y.x));
   }
 }
 return R;
}
int main(int argc,char**argv){
 if(argc<4)return 1;
 z=strtold(argv[1],nullptr);
 t0=sqrtl(z)/(1+sqrtl(1-z));eta=(1+t0)/2;
 int mode=atoi(argv[2]),n=atoi(argv[3]);
 int d=argc>4?atoi(argv[4]):-2,na=argc>5?atoi(argv[5]):n,nb=argc>6?atoi(argv[6]):n,dr=argc>7?atoi(argv[7]):3,db=argc>8?atoi(argv[8]):2;
 T q=argc>9?strtold(argv[9],nullptr):1;
 if(mode==2){
  for(int s=0;s<6;s++){
    T x=.37L,b=.46L,r=.86L;
    auto j=edge(s,x,b,r);
    for(auto y:{1.e-3L,1.e-5L,1.e-6L}) {
     V m=Br(s,x,y,b,r,true);
     for(int i=0;i<2;i++) {
       T v=j[i].c+j[i].m*logl(y);
       printf("%d %d %Lg %15.9Lg %15.9Lg %12.4Lg\n",s,i,y,v,m[i+2],(m[i+2]-v)/(1+fabsl(v)));
     }
    }
  }
  return 0;
 }
 auto v=(mode==0||mode==4)?Anew(n,d,na,nb,dr,db,q,mode==4):Bnew(n,d,na,nb,dr,db,q,mode==3);
 for(auto i:v) printf(" %.18Lg",i); puts("");
}
