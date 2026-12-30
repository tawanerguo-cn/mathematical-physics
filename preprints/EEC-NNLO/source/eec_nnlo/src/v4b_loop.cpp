// Direct s34 one-loop contribution. Pairs PP,SS,PS and structures W,Y.
#include "v4b_geom.hpp"
#include "v4b_branch.hpp"
using Series=std::array<T,5>;
struct Pair {Series W,Y;};
struct Row {Pair part[3][2][2];};
const T l2=2.5L-11*pi*pi/12,l3=3-5*1.2020569031595942854L,l4=17.L/4-59*pi*pi*pi*pi/360;
inline void add(Pair& p,T a,T b,T c,T d,T e,T f,T Z,T w,T arg){
    T W[5]={},Y[5]={};branch(a,b,c,d,e,f,Z,W,Y);
    T L=3-log(arg*f);
    T h[5]={1,L,l2+L*L/2,l3+L*l2+L*L*L/6,l4+l2*l2/2+L*l3+L*L*l2/2+sq(L*L)/24};
    for(int i=0;i<=4;i++)for(int j=0;j<=i;j++){
        p.W[i]+=w*h[i-j]*W[j];
        p.Y[i]+=w*h[i-j]*Y[j];
    }
}
Row value(int sector,T X,T Y,T beta,T r){
    auto [g,a,b,u,h,v,k,m,P,Q,L,w,arg]=geometry(sector,X,Y,beta,r);
    Row out={};int t=(sector>=4),sx=(sector<5);
    T F=arg/(sx?X*X:1),G=(t?1:Y*Y);
    auto orientation=[&](T b,T c,T d,T e,T U,T V,int i,int j){
        add(out.part[0][sx][t],g,b,c,d,e,m,P,w,F/(t?Y*Y:1));
        add(out.part[1][0][0],m,b,d,c,e,g,P,w,arg);
        add(out.part[2][0][0],b,g,c,d,m,e,U,w,arg);
        add(out.part[2][sx][i],e,g,d,c,m,b,U,w,F/(i?G:1));
        add(out.part[2][sx][j],c,g,b,e,m,d,V,w,F/(j?G:1));
        add(out.part[2][0][0],d,g,e,b,m,c,V,w,arg);
    };
    orientation(a*u,a*h,b*v,b*k,Q,L,1-t,0);
    orientation(a*v,a*k,b*u,b*h,L,Q,0,1-t);
    return out;
}

void accumulate(Series& r,const Series& A,const Series& B,const Series& C,const Series& D,int shift,T w,T g){
    T f=1;
    for(int i=0;i<=4-shift;i++){
        for(int j=0;j<=4-shift-i;j++)r[shift+i+j]+=w*f*(A[j]-B[j]-C[j]+D[j]);
        f*=g/(i+1);
    }
}
void collect(std::array<Pair,3>& res,const Row& O,const Row& A,const Row& B,const Row& M,
             int shift,T dx,T dy,T w){
    Series zero={};
    for(int k=0;k<3;k++)for(int i=0;i<2;i++)for(int j=0;j<2;j++){
        int s=4+2*i,t=2+2*j;
        auto &o=O.part[k][i][j],&a=A.part[k][i][j],&b=B.part[k][i][j],&m=M.part[k][i][j];
        for(auto h:{&Pair::W,&Pair::Y}){
            Series& r=res[k].*h;
            if(shift==0)accumulate(r,o.*h,zero,zero,zero,0,w/(s*t),0);
            if(shift==1){
                accumulate(r,a.*h,o.*h,zero,zero,1,-w/t,s*dx);
                accumulate(r,b.*h,o.*h,zero,zero,1,-w/s,t*dy);
            }
            if(shift==2)accumulate(r,m.*h,a.*h,b.*h,o.*h,2,w,s*dx+t*dy);
        }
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
    std::array<Pair,3> res={};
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
    for(auto& p:res){
        for(auto h:{&Pair::W,&Pair::Y})for(T x:p.*h)printf(" %.18Lg",(long double)x);
        puts("");
    }
}
