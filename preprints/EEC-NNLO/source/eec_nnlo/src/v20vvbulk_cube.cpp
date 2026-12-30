// Positive joint charts, unrenormalized three-mass triangle. See v20vvbulk_cube.md.
#include <algorithm>
#include <array>
#include <iomanip>
#include <iostream>
#include <fstream>
#include <cmath>
#include <chrono>
#include "v4b_geom.hpp"
#include "geometry.hpp"
using Jet=std::array<T,5>;
#if defined(__AVX512F__)
constexpr int B=8;
#elif defined(__AVX2__)
constexpr int B=4;
#else
constexpr int B=1;
#endif
typedef double W __attribute__((vector_size(8*B),aligned(8)));
#ifdef CUBEBUBBLE
#include "cube2.hpp"
#else
#include "cube22.hpp"
#endif
Jet mul(const Jet&a,const Jet&b){
    Jet r{};for(int j=0;j<5;++j)for(int k=0;k<5-j;++k)r[j+k]+=a[j]*b[k];return r;
}
Jet plus(Jet a,const Jet&b){for(int i=0;i<5;++i)a[i]+=b[i];return a;}
Jet scale(Jet a,T b){for(auto&v:a)v*=b;return a;}
Jet shift(Jet a,int n){for(int j=4;j>=0;j--)a[j]=j<n?0:a[j-n];return a;}
Jet moment(int k,int d){
    Jet p{1},q{1},v{};int order=(d>0);
    for(int j=0;j<k;j++)p=mul(p,{T(-d-j),1});
    for(int j=1;j<=k+1;j++){
        if(j==d)order--;
        else q=mul(q,{T(j-d),1});
    }
    p=shift(p,order);
    for(int j=0;j<5;j++){
        T a=p[j];for(int h=1;h<=j;h++)a-=q[h]*v[j-h];v[j]=a/q[0];
    }
    return v;
}
Jet norm(T l){
    constexpr T z2=1.64493406684822643647L,z3=1.2020569031595942854L,z4=1.082323233711138191516L;
    constexpr T c2=.5L-4.5L*z2,c3=3*z3-1.L/3,c4=.25L-45*z4/4;
    return {1,l,c2+l*l/2,c3+c2*l+l*l*l/6,c4+c3*l+c2*c2/2+c2*l*l/2+sq(l*l)/24};
}
struct CubeNode{T x,l;Jet w;};
using Grid=std::vector<CubeNode>;
Grid g[4][16],bgrid[3];
T split=0,pin=0;
int extra=0;
Grid rule(int n,int d,int a,bool beta=false){
    Grid out;
    if(d==1&&pin>0){
        out=rule(n,0,a);
        Jet w{1./a};
        for(auto& t:out){
            t.w=shift(t.w,1);
            w=plus(w,scale(t.w,-1));
        }
        out.push_back(CubeNode{pin,a*std::log(pin),w});
        return out;
    }
    T cut=(d==3&&split>0)?split:1;
    for(auto t:gauss(d==3&&extra>0?extra:n)){
        Jet w{};T pk=1,prev=0;
        for(int k=0;k<(d==3&&extra>0?extra:n);k++){
            w=plus(w,scale(moment(k,d),pk*(2*k+1)*t.w));
            T next=((2*k+1)*(2*t.x-1)*pk-k*prev)/(k+1);prev=pk;pk=next;
        }
        T c=(d?1.L/a:1)*powl(t.x,d-1+int(beta));
        for(T &v:w){v*=c;c*=a;}
        out.push_back(CubeNode{T(t.x*cut),T(a*logl(t.x)),w});
    }
    if(cut<1)for(auto t:gauss(n)){
        T x=cut+(1-cut)*t.x;
        out.push_back(CubeNode{x,0,Jet{0,T(t.w)*(1-cut)/x}});
    }
    return out;
}
struct Row{
 int s,j,rev,det,o[10],t[3],R[5][5],d[5],v[5];
 bool read(std::istream&f){
    if(!(f>>s>>j>>rev>>det))return false;
    for(int&x:o)f>>x;
    for(int&x:t)f>>x;
    for(auto&r:R)for(int&x:r)f>>x;
    for(int&x:d)f>>x;
    for(int&x:v)f>>x;
    return true;
 }
};
struct Batch{
    int i=0;
    W e[10]{},a[3]{},f{},w[5]{},res[10]{};
    __attribute__((noinline)) void flush(){
        for(;i<B;i++){
            for(W&x:e)x[i]=1;
            for(W&x:a)x[i]=1;
            for(W&x:w)x[i]=0;
            f[i]=1;
        }
        W q[10]{};
        kernel(e,a,f,q);
        for(int c=0;c<2;c++)for(int j=0;j<5;j++)for(int k=0;k<=j;k++)res[5*c+j]+=q[5*c+k]*w[j-k];
        i=0;
    }
    void add(T*E,T*A,T F,const Jet&wt){
        for(int j=0;j<10;j++)e[j][i]=E[j];
        for(int j=0;j<3;j++)a[j][i]=A[j];
        f[i]=F;
        for(int j=0;j<5;j++)w[j][i]=wt[j];
        if(++i==B)flush();
    }
};
using Output=std::array<long double,10>;
long long work=0;
void calc(Row&row,Output&tot){
 int ndi=0;
 for(int d:row.d)ndi+=(d>0);
 auto grid=[&](int j)->const Grid&{
#ifdef CUBEBUBBLE
   static Grid unit{{1,0,Jet{1}}};
   if(j==4)return unit;
#endif
   return g[row.d[j]][row.v[j]];
 };
 Batch batch;
 for(auto&p:grid(0))for(auto&q:grid(1))for(auto&r:grid(2))for(auto&s:grid(3))for(auto&t:grid(4)){
    T in[]={p.x,q.x,r.x,s.x,t.x};
    T u[5]={1,1,1,1,1};
    for(int j=0;j<5;j++)for(int h=0;h<5;h++)for(int l=0;l<row.R[j][h];l++)u[h]*=in[j];
    T X=u[0],Y=u[1],J=1;
    if(row.s<4){
        if(row.j==0)X*=.5;
        else X=1-u[0]*.5,J=u[0]/(2*X);
    }else if(row.s==4){
        if(row.j==0)X*=.5;
        else if(row.j==1)X=1-u[0]*.5,Y*=.5,J=u[0]/(2*X);
        else{
            X=1-u[0]*.5;Y=1-u[0]*u[1]*.5;
            J=sq(u[0])*u[1]/(4*X*Y);
            if(row.j==3)std::swap(X,Y);
        }
    }else{
        if(row.j==0)Y*=.5;
        else Y=1-.5*u[1],J=u[1]/(2*Y);
    }
#ifdef CUBEBUBBLE
    T A[3],zeta=1/(1+u[3]);
    A[row.t[0]]=zeta;A[row.t[1]]=u[3]*zeta;A[2]=1;
#else
    T A[3],zeta=1/(1+u[3]+u[4]);
    A[row.t[0]]=zeta;A[row.t[1]]=u[3]*zeta;A[row.t[2]]=u[4]*zeta;
#endif
    // image4 uses dr here. The joint monomial map is over dlog r.
    T measure=J*u[2]*row.det*A[0]*A[1]*A[2];
    T l=-1-p.l-q.l-r.l-s.l-t.l;
    Jet w=shift(mul(mul(p.w,q.w),mul(mul(r.w,s.w),t.w)),3-ndi);
    for(auto&b:bgrid[(row.s==1||row.s==3)?0:2]){
        auto I=image4(row.s,X,Y,b.x,u[2]);
        int rv=row.rev;
        T E[]={I.g,I.A*(rv?I.v:I.u),I.A*(rv?I.k:I.h),I.B*(rv?I.u:I.v),I.B*(rv?I.h:I.k),I.m,0,0,0,0};
        E[6]=E[0]+E[1]+E[3];E[7]=E[0]+E[2]+E[4];E[8]=E[1]+E[2]+E[5];E[9]=E[3]+E[4]+E[5];
        T e[10];
        for(int j=0;j<10;j++)e[j]=E[row.o[j]];
#ifdef CUBEBUBBLE
        T F=A[0]*A[1]*e[0];
#else
        T F=A[0]*A[1]*e[0]+A[1]*A[2]*e[5]+A[0]*A[2];
#endif
        Jet ww=scale(mul(mul(w,b.w),norm(l-b.l+I.lnarg+std::log(F))),measure*I.w);
        batch.add(e,A,F,ww);
        work++;
    }
 }
 if(batch.i)batch.flush();
 for(int j=0;j<10;j++)for(int k=0;k<B;k++)tot[j]+=batch.res[j][k];
}
int main(int argc,char**argv){
 if(argc<4)return 2;
 auto start=std::chrono::steady_clock::now();
 std::ifstream tab(argv[1]);if(!tab)return 3;
 z=strtold(argv[2],nullptr);t0=sqrtl(z)/(1+sqrtl(1-z));eta=(1+t0)/2;
 int n=atoi(argv[3]);
 if(argc>4)split=strtold(argv[4],nullptr);
 if(argc>5)extra=atoi(argv[5]);
 int first=argc>6?atoi(argv[6]):0,last=argc>7?atoi(argv[7]):10000000;
 if(argc>8)pin=strtold(argv[8],nullptr);
 for(int d:{0,1,3})for(int a=(d>0);a<16;a++)g[d][a]=rule(n,d,a);
 for(int a:{0,2})bgrid[a]=rule(n,0,a,true);
 Output tot{};Row row;int id=0;
 while(row.read(tab)){if(id>=first&&id<last)calc(row,tot);id++;}
 for(int j=0;j<10;j++)std::cout<<std::setprecision(18)<<tot[j]<<(j%5==4?"\n":" ");
 std::cerr<<work<<" evaluations, "<<std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()<<" seconds\n";
}
