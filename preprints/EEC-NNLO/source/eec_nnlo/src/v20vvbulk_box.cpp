// Final nonzero FFf box family. Common Legendre cards are compiled from cube.cpp.
#include "box112.hpp"
struct BoxRow{
 int s,j,rev,det,o[10],t[4],R[6][6],d[6],v[6];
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
struct BoxBatch{
    int i=0;
    W e[14]{},w[4]{},res[4]{};
    __attribute__((noinline)) void flush(){
        for(;i<B;i++){
            for(W&x:e)x[i]=1;
            for(W&x:w)x[i]=0;
        }
        W q[4]{};
        boxkernel(e,q);
        for(int j=0;j<4;j++)for(int k=0;k<=j;k++)res[j]+=q[k]*w[j-k];
        i=0;
    }
    void add(T*E,T*A,const Jet&wt){
        for(int j=0;j<10;j++)e[j][i]=E[j];
        for(int j=0;j<4;j++)e[10+j][i]=A[j];
        for(int j=0;j<4;j++)w[j][i]=wt[j];
        if(++i==B)flush();
    }
};
using Output=std::array<long double,4>;
long long work=0;
void calc(BoxRow&row,Output&tot){
 int ndi=0;
 for(int d:row.d)ndi+=(d>0);
 auto grid=[&](int j)->const Grid&{return g[row.d[j]][row.v[j]];};
 BoxBatch batch;
 for(auto&p:grid(0))for(auto&q:grid(1))for(auto&r:grid(2))for(auto&s:grid(3))for(auto&t:grid(4))for(auto&v:grid(5)){
    T in[]={p.x,q.x,r.x,s.x,t.x,v.x};
    T u[6]={1,1,1,1,1,1};
    for(int j=0;j<6;j++)for(int h=0;h<6;h++)for(int l=0;l<row.R[j][h];l++)u[h]*=in[j];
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
    T A[4],zeta=1/(1+u[3]+u[4]+u[5]);
    A[row.t[0]]=zeta;A[row.t[1]]=u[3]*zeta;A[row.t[2]]=u[4]*zeta;A[row.t[3]]=u[5]*zeta;
    T measure=J*u[2]*row.det*A[0]*A[1]*A[2]*A[3];
    T l=-1-p.l-q.l-r.l-s.l-t.l-v.l;
    Jet w=shift(mul(mul(p.w,q.w),mul(mul(r.w,s.w),mul(t.w,v.w))),3-ndi);
    for(auto&b:bgrid[(row.s==1||row.s==3)?0:2]){
        auto I=image4(row.s,X,Y,b.x,u[2]);
        int rv=row.rev;
        T E[]={I.g,I.A*(rv?I.v:I.u),I.A*(rv?I.k:I.h),I.B*(rv?I.u:I.v),I.B*(rv?I.h:I.k),I.m,0,0,0,0};
        E[6]=E[0]+E[1]+E[3];E[7]=E[0]+E[2]+E[4];E[8]=E[1]+E[2]+E[5];E[9]=E[3]+E[4]+E[5];
        T e[10];
        for(int j=0;j<10;j++)e[j]=E[row.o[j]];
        T F=A[0]*A[2]*e[0]+A[1]*A[3]*e[9]+A[2]*A[3]*e[5]+A[0]*A[3];
        Jet ww=scale(mul(mul(w,b.w),norm(l-b.l+I.lnarg+std::log(F))),measure*I.w/sq(F));
        batch.add(e,A,ww);
        work++;
    }
 }
 if(batch.i)batch.flush();
 for(int j=0;j<4;j++)for(int k=0;k<B;k++)tot[j]+=batch.res[j][k];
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
 Output tot{};BoxRow row;int id=0;
 while(row.read(tab)){if(id>=first&&id<last)calc(row,tot);id++;}
 std::cout<<"0 ";for(int j=0;j<4;j++)std::cout<<std::setprecision(18)<<tot[j]<<(j==3?"\n":" ");
 std::cerr<<work<<" evaluations, "<<std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()<<" seconds\n";
}
