#include "v20purespin_reference.hpp"
#include <cmath>
#include <array>
#include <algorithm>
#ifdef _WIN32
#define API extern "C" __declspec(dllexport)
#else
#define API extern "C"
#endif
namespace cm {
using std::sqrt;
using std::log;
using T=double;
using V=std::array<T,5>;
using L=std::array<long double,5>;
constexpr int perm[][3]={{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}};
template<class F> inline F sq(F x){return x*x;}
template<class F> struct Local {
    F C,D,N;
    Local(F A,F B,const F*u,const F*v,const F*c,const F*s,bool stable=true){
        using Z=purespin::detail::C<F>;
        purespin::detail::Fast<F> f(A,B,u,v,c,s);
        N=f.value(u,v)/(A*B);D=f.H;
        F a[3];Z b[3],z=f.total;
        F E[3],e[3][3];
        for(int i=0;i<3;i++){
            a[i]=sqrt(u[i]);b[i]=Z(c[i],s[i])*sqrt(v[i]);
            E[i]=A*v[i]+B*u[i];
            for(int j=0;j<i;j++){
                e[i][j]=(b[i]*a[j]-b[j]*a[i]).sq();
                E[i]+=e[i][j];E[j]+=e[i][j];
            }
        }
        if(!stable){
            F acc=A*B;
            for(int i=0;i<3;i++)if(E[i]){
                acc+=(A*sq(v[i])+B*sq(u[i]))/E[i];
                for(int j=0;j<i;j++)if(E[j])acc+=sq(e[i][j])/(E[i]*E[j]);
            }
            C=3*(1-acc);
        }else{
            F sum=A*B*z.sq();
            for(int i=0;i<3;i++)if(E[i]){
                Z k=Z(a[i])-z.cc()*b[i],l=b[i]-z*a[i];
                sum+=(A*v[i]*k.sq()+B*u[i]*l.sq())/E[i];
                for(int j=0;j<i;j++)if(e[i][j]>0&&E[j])
                    sum+=e[i][j]*(k*a[j]+b[j].cc()*l).sq()/(E[i]*E[j]);
            }
            C=3*sum/D;
        }
    }
};
inline V times(const V&a,const T*b){
    V z{};
    for(int i=0;i<5;i++)for(int j=0;i+j<5;j++)z[i+j]+=a[i]*b[j];
    return z;
}
struct Cube {
    int chart,flag,ordinary,last;
    int n,m,ny;const T *rad,*az,*ang,*ygrid;
    T r[4];L out{};
    inline void leaf(int face,const V&W){
        int first=0;
        while(first<5&&!W[first])++first;
        if(first==5||first>last)return;
        const int*q=perm[chart];
        const T U0=1/(1+r[0]+r[0]*r[1]),V0=1/(1+r[2]+r[2]*r[3]);
        const T f[3]={U0,U0*r[0],U0*r[0]*r[1]};
        T g[3];g[q[0]]=V0;g[q[1]]=V0*r[2];g[q[2]]=g[q[1]]*r[3];
        const T bas=3*log(U0*V0);
        const int nphi=face<0?m:ordinary;
        int ax=face<0?0:face<2?1:face==2?(q[0]==1?2:1):(q[2]==1?2:1);
        for(int j=0;j<ny;j++){
            auto b=ygrid+5*j;
            const T U=b[0],Vv=b[1],A=b[2],B=b[3],wt=b[4];
            T u[3],v[3];
            for(int i=0;i<3;i++){u[i]=f[i]*U;v[i]=g[i]*Vv;}
            const T l0=bas+3*log(U*Vv);
            V block{};
            for(int i=0;i<nphi;i++){
                const T*z=(face<0?ang:az)+5*i;
                T c[3]={1,z[0],z[2]},s[3]={0,z[1],z[3]};
                if(ax==2){std::swap(c[1],c[2]);std::swap(s[1],s[2]);}
                Local<T> t(A,B,u,v,c,s,!(flag&1));
                T a=t.N*t.C*z[4]/(t.D*t.D*t.D);
                block[0]+=a;
                if(first<last){
                    const T l=l0-3*log(t.D);
                    for(int k=1;k<=last-first;k++){a*=l/k;block[k]+=a;}
                }
            }
            for(int k=first;k<=last;k++)for(int l=0;l+k<=last;l++)
                out[l+k]+=static_cast<long double>(wt*block[l])*W[k];
        }
    }
    void rec(int j,int face,const V&W,int mask){
        if(j==4){leaf(face,W);return;}
        auto R=rad+(j%2)*n*6;
        int first=__builtin_ctz(unsigned(mask|16));
        for(int k=0;k<(j==first&&mask>=0?1:n);k++){
            r[j]=R[6*k];T v[5];
            for(int l=0;l<5;l++)v[l]=R[6*k+1+l];
            if(mask>=0){
                if(j<first)v[0]=0;
                if(j==first)for(int l=1;l<5;l++)v[l]=0;
            }
            auto h=times(W,v);
            int need=0;
            while(need<=last&&!h[need])++need;
            if(need<=last)rec(j+1,face<0&&k==0?j:face,h,mask);
        }
    }
};
API void tensor(int chart,int mask,int flag,int last,int n,int m,int ordinary,int ny,
                const T*rad,const T*az,const T*ang,const T*ygrid,double*result){
    Cube h{chart,flag,ordinary,last,n,m,ny,rad,az,ang,ygrid};
    h.rec(0,-1,{1,0,0,0,0},mask);
    for(int j=0;j<5;j++)result[j]=double(h.out[j])*6;
}
API void local(int n,const double*data,double*out){
    for(int p=0;p<n;p++,data+=8,out+=6){
        long double u[3],v[3],c[3],s[3],A=1,B=1;
        for(int i=0;i<3;i++){
            u[i]=data[i];v[i]=data[i+3];A-=u[i];B-=v[i];
            c[i]=cosl(i?data[i+5]:0);s[i]=sinl(i?data[i+5]:0);
        }
        Local<long double> a(A,B,u,v,c,s),b(A,B,u,v,c,s,false);
        out[0]=a.C;out[1]=b.C;out[2]=a.D;out[3]=a.N;
        out[4]=purespin::recursive(A,B,u,v,c,s)/(A*B);
        out[5]=a.C*a.N/(a.D*a.D*a.D);
    }
}
}

