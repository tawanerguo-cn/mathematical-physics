// Direct unsubtracted four-body CDR gg cut. Build after v4b_codegen.py.
#include "v4b_geom.hpp"
#include "v4b_poly.hpp"
using V=std::array<T,8>;
void channels(T g,T b,T c,T d,T e,T m,T X,T Y,T Z,T *F,T *A){
    gg(g,b,c,d,e,m,X,F,A);
    gg(m,b,d,c,e,g,X,F,A);
    gg(b,g,c,d,m,e,Y,F,A);
    gg(e,g,d,c,m,b,Y,F,A);
    gg(c,g,b,e,m,d,Z,F,A);
    gg(d,g,e,b,m,c,Z,F,A);
}
V value(int sector,T X,T Y,T beta,T r){
    auto [g,a,b,u,h,v,k,m,P,Q,L,w,arg]=geometry(sector,X,Y,beta,r);
    V out={};
    channels(g,a*u,a*h,b*v,b*k,m,P,Q,L,out.data(),out.data()+4);
    channels(g,a*v,a*k,b*u,b*h,m,P,L,Q,out.data(),out.data()+4);
    T l=1-logl(arg);
    T c2=.5L-pi*pi/3,c3=1.L/3-8*1.2020569031595942854L/3;
    T p[4]={1,l,c2+l*l/2,c3+c2*l+l*l*l/6};
    for(int k:{0,4})for(int i=3;i>=0;i--){
        T a=0;
        for(int j=0;j<=i;j++)a+=out[k+j]*p[i-j];
        out[k+i]=w*a;
    }
    return out;
}
V integrate(int n,int d){
    V res={};
    auto g=grid(n,d),u=grid(n,3),a=grid(n,4);
    for(int sector=0;sector<6;sector++){
        for(auto r:a)for(auto v:u){
            T H=r.w*v.w;
            V O=value(sector,tiny,tiny,v.x,r.x);
            std::vector<V> A,B;
            for(int j=0;j<8;j++)res[j]+=H*O[j]/8;
            for(auto p:g){
                A.push_back(value(sector,p.x,tiny,v.x,r.x));
                B.push_back(value(sector,tiny,p.x,v.x,r.x));
                V &X=A.back(),&Y=B.back();
                T dx=-4*logl(p.x),dy=dx/2,h=p.w*H/p.x;
                for(int k:{0,4}){
                    T s=X[k]-O[k],t=Y[k]-O[k];
                    T u=X[k+1]-O[k+1],v=Y[k+1]-O[k+1];
                    res[k+1]-=h*(s/2+t/4);
                    res[k+2]-=h*((u+dx*s)/2+(v+dy*t)/4);
                    res[k+3]-=h*((X[k+2]-O[k+2]+dx*(u+dx*s/2))/2+(Y[k+2]-O[k+2]+dy*(v+dy*t/2))/4);
                }
            }
            for(int i=0;i<n;i++)for(int j=0;j<n;j++){
                auto x=g[i],y=g[j];
                V R=value(sector,x.x,y.x,v.x,r.x);
                T w=H*x.w*y.w/(x.x*y.x),d=-4*logl(x.x)-2*logl(y.x);
                for(int k:{0,4}){
                    T f=R[k]-A[i][k]-B[j][k]+O[k];
                    T t=R[k+1]-A[i][k+1]-B[j][k+1]+O[k+1];
                    res[k+2]+=w*f;
                    res[k+3]+=w*(t+d*f);
                }
            }
        }
    }
    return res;
}
int main(int argc,char**argv){
    if(argc<3){fprintf(stderr,"usage: v4b_gg z n [mapping] [boundary]\n");return 2;}
    z=strtold(argv[1],nullptr);
    int n=atoi(argv[2]),d=argc>3?atoi(argv[3]):-3;
    if(argc>4)tiny=strtold(argv[4],nullptr);
    if(!(z>0 && z<1 && n>0 && d>=-4 && d<=4 && d!=0 && d!=-1 && tiny>0 && tiny<1))return 2;
    t0=sqrtl(z)/(1+sqrtl(1-z));eta=(1+t0)/2;
    V res=integrate(n,d);
    for(auto x:res)printf(" %.18Lg",(long double)x);
    puts("");
}
