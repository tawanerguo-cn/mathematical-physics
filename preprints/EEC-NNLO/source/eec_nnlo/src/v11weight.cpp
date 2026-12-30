#include "v4b_geom.hpp"
#include "v4b_poly.hpp"
#include "w.hpp"
using S=std::array<T,5>;
using V=std::array<S,5>;
struct Row {V part[4];};
const int order[6][6]={{0,1,2,3,4,5},{5,1,3,2,4,0},{1,0,2,3,5,4},{4,0,3,2,5,1},{2,0,1,4,5,3},{3,0,4,1,5,2}};
Row value(int sector,T X,T Y,T beta,T r){
 auto [g,a,b,u,h,v,k,m,P,Q,L,w,arg]=geometry(sector,X,Y,beta,r);
 Row out={};
 if(sector==5 && X==tiny)return out;
 bool sx=sector<5,sy=sector<4;
 T c2=.5-pi*pi/3,c3=1.L/3-8*1.2020569031595942854L/3,c4=.25L-4*sq(pi*pi)/90;
 for(int rev=0;rev<2;rev++){
  T edge[]={g,a*(rev?v:u),a*(rev?k:h),b*(rev?u:v),b*(rev?h:k),m};
  T Z[]={P,rev?L:Q,rev?Q:L};
  int mask[]={0,2*sx+sy*(1-rev),0,2*sx+sy*rev,0,2*sx+(!sy)};
  V accum[6]={};
  for(int i=0;i<6;i++){
   auto o=order[i];
   T t[6];for(int j=0;j<6;j++)t[j]=edge[o[j]];
   S G={},A={},D={},E={},B={},R={};
   gg(t[0],t[1],t[2],t[3],t[4],t[5],Z[i/2],G.data(),A.data());
   delta(t[0],t[1],t[2],t[3],t[4],t[5],R.data());
   tree3(t[0],t[1],t[2],t[3],t[4],t[5],Z[i/2],D.data());
   if(X!=tiny&&Y!=tiny){
     tree4(t[0],t[1],t[2],t[3],t[4],t[5],0,E.data());
     tree4(t[0],t[4],t[3],t[2],t[1],t[5],0,E.data());
     tree4(t[0],t[2],t[1],t[4],t[3],t[5],0,B.data());
     tree4(t[0],t[3],t[4],t[1],t[2],t[5],0,B.data());
   }
   for(int j=0;j<5;j++){
     auto &qa=accum[o[0]],&gg0=accum[o[5]];
     qa[0][j]+=2*G[j];qa[1][j]+=2*(A[j]-G[j]);qa[2][j]+=G[j]/2-A[j];
     gg0[2][j]+=A[j]+G[j]/2;
     for(int l:{0,5}){accum[o[l]][3][j]+=2*D[j];accum[o[l]][4][j]-=D[j];}
     for(int l:{1,2,3,4}){
       auto &U=accum[o[l]];
       U[1][j]+=G[j];U[2][j]+=-G[j]/4+A[j]/2+((l==1||l==4)?1:-1)*R[j]/4;
       U[4][j]+=D[j]/2;
     }
     for(int l=0;l<6;l++){
       auto &U=accum[o[l]];
       T e=E[j],f=B[j];
       if(l==1||l==4)std::swap(e,f);
       if(l==0||l==5)e+=f,f=0;
       U[0][j]+=2*(e-f);U[1][j]+=-2*e+3*f;U[2][j]+=e/2-f;
     }
   }
  }
  for(int i=0;i<6;i++){
    int d=mask[i];
    T l=1-log(arg*edge[i]/((d&2)?X*X:1)/((d&1)?Y*Y:1));
    S p={1,l,c2+l*l/2,c3+c2*l+l*l*l/6,c4+c3*l+c2*c2/2+c2*l*l/2+sq(l*l)/24};
    for(int j=0;j<5;j++)for(int s=0;s<=4;s++)for(int t=0;t<=s;t++)
       out.part[d][j][s]+=w*accum[i][j][t]*p[s-t];
  }
 }
 return out;
}

using Series=S;
void accumulate(Series& r,const Series& A,const Series& B,const Series& C,const Series& D,int shift,T w,T g){
    T f=1;
    for(int i=0;i<=4-shift;i++){
        for(int j=0;j<=4-shift-i;j++)r[shift+i+j]+=w*f*(A[j]-B[j]-C[j]+D[j]);
        f*=g/(i+1);
    }
}

void collect(V& res,const Row&O,const Row&A,const Row&B,const Row&M,int shift,T dx,T dy,T w){
 S zero={};
 for(int i=0;i<4;i++)for(int j=0;j<5;j++){
    int s=4+(i&2),t=2+2*(i&1);
    auto &o=O.part[i][j],&a=A.part[i][j],&b=B.part[i][j],&m=M.part[i][j];auto &r=res[j];
    if(!shift)accumulate(r,o,zero,zero,zero,0,w/(s*t),0);
    if(shift==1){
        accumulate(r,a,o,zero,zero,1,-w/t,s*dx);
        accumulate(r,b,o,zero,zero,1,-w/s,t*dy);
    }
    if(shift==2)accumulate(r,m,a,b,o,2,w,s*dx+t*dy);
 }
}
int main(int argc,char**argv){
    if(argc<3)return 2;
    z=strtold(argv[1],nullptr);
    int n=atoi(argv[2]),d=argc>3?atoi(argv[3]):-3;
    if(argc>4)tiny=strtold(argv[4],nullptr);
    if(!(z>0 && z<1 && n>0 && d>=-4 && d<=4 && d!=0 && d!=-1 && tiny>0 && tiny<1))return 2;
    t0=sqrtl(z)/(1+sqrtl(1-z));eta=(1+t0)/2;
    auto g=grid(n,d),u=grid(n,3),a=grid(n,4);
    V res={};
    for(int sector=0;sector<6;sector++)for(auto r:a)for(auto v:u){
        T H=r.w*v.w;
        Row O=value(sector,tiny,tiny,v.x,r.x);
        std::vector<Row> A,B;
        collect(res,O,O,O,O,0,0,0,H);
        for(auto p:g){
            A.push_back(value(sector,p.x,tiny,v.x,r.x));
            B.push_back(value(sector,tiny,p.x,v.x,r.x));
            collect(res,O,A.back(),B.back(),O,1,-log(p.x),-log(p.x),H*p.w/p.x);
        }
        for(int i=0;i<n;i++)for(int j=0;j<n;j++){
            auto x=g[i],y=g[j];
            Row M=value(sector,x.x,y.x,v.x,r.x);
            collect(res,O,A[i],B[j],M,2,-log(x.x),-log(y.x),H*x.w*y.w/(x.x*y.x));
        }
    }
for(auto &p:res)for(T x:p)printf(" %.18Lg",(long double)x);
}
