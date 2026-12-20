#include "v20np5fa_spin.hpp"
#include <cmath>
#include <array>
#include <algorithm>
#include <cstring>
#ifdef _WIN32
#define API extern "C" __declspec(dllexport)
#else
#define API extern "C"
#endif
namespace fareal {
#ifdef LONG
using T=long double;
#else
using T=double;
#endif
using Engine=ordered5::Kernel<T>;
using C=Engine::C;
using std::sqrt;using std::log;using std::exp;using std::log1p;using std::expm1;
constexpr T pi=T(3.14159265358979323846264338327950288L);
struct Chart {
    int m,n,k; // measured pair, reference leg
    int i,j;   // unmeasured legs in angular chart order
    int type;  // 0 independent; 1-3 left/middle/right; 4-5 pair left/right
    int side,energy,split,ref; // independent nearest fixed, energy ordering, sector split, reflection multiplicity
    int active,rate[4];
};
inline C phase(T x){return C(std::cos(x),std::sin(x));}
struct Az {
    C a,b;T weight;
    Az(int type,T u,T v):weight(1){
        const T phi=(type>=4?pi:2*pi)*(u-T(.5));
        a=phase(phi);b=phase(2*pi*v);
        if(type>=4){a=a*std::min(2*a.r,T(.5)/a.r);weight=T(.5);}
        else if(type&&a.r>T(.5))a=a*(T(.5)/a.r);
    }
};
struct Point{
    C p[5],q[5],d[5][5];
    T E[5],jac;
    inline C det(int i,int j)const{return p[i]*q[j]-p[j]*q[i];}
    inline void set(int i,int j,C x){d[i][j]=x;d[j][i]=-x;}
    inline void line(int i,int l,int h,C a,C b,int m,int n,int k){
        p[i]=p[l]*a+p[h]*b;q[i]=q[l]*a+q[h]*b;
        for(int j:{m,n,k})set(i,j,d[l][j]*a+d[h][j]*b);
    }
    inline void angular(const Chart&ch,T x,T y,const Az&f,bool mobius=false){
        const int m=ch.m,n=ch.n,k=ch.k,i=ch.i,j=ch.j;
        p[m]=C(1);q[n]=C(1);p[k]=q[k]=C(1);
        set(m,n,C(1));set(m,k,C(1));set(n,k,C(-1));
        jac=f.weight;
        if(!ch.type){
            int a=(i+4)%5,b=(i+1)%5,c=(j+4)%5,h=(j+1)%5;
            if(ch.side&1)std::swap(a,b);
            if(ch.side&2)std::swap(c,h);
            C z=f.a*sqrt(x),w=f.b*sqrt(y);
            line(i,a,b,C(1),z,m,n,k);line(j,c,h,C(1),w,m,n,k);
            set(i,j,d[a][c]+d[a][h]*w+d[b][c]*z+d[b][h]*z*w);
        }else{
            const int first=ch.side?j:i,last=ch.side?i:j;
            int l=(first+4)%5,r=(last+1)%5;
            int type=ch.type;
            T u=sqrt(x),v=sqrt(y);
            if(mobius){
                C z=f.a*u,k0=C(1)+z,det=f.b*v;
                if(type==1){
                    line(i,l,r,C(1),f.b*z*v,m,n,k);
                    line(j,l,r,C(1),f.b*k0*v,m,n,k);
                }else if(type==2){
                    line(i,l,r,C(1),f.b*z,m,n,k);
                    line(j,l,r,C(v),f.b*(C(1)+z*v),m,n,k);
                    det=f.b;
                }else if(type==3){
                    line(i,l,r,C(v),f.b,m,n,k);
                    line(j,l,r,z*v,f.b*k0,m,n,k);
                }else if(type==4){
                    line(i,l,r,C(1),f.b*v,m,n,k);
                    line(j,l,r,C(1),f.b*k0*v,m,n,k);
                    det=det*z;
                }else{
                    line(i,l,r,C(v),f.b,m,n,k);
                    line(j,l,r,C(v),f.b*k0,m,n,k);
                    det=det*z;
                }
                set(i,j,d[l][r]*det);
                return;
            }
            C z=f.a*u,iz;
            if(type==2)z=z*v;
            if(type>=4){iz=z;z=C(1)-iz;jac/=z.sq();}
            else{iz=C(1)-z;jac/=iz.sq();}
            if(ch.side)jac*=z.sq();
            if(type==1||type==4){
                line(i,l,r,C(1),f.b*z*v,m,n,k);
                line(j,l,r,C(1),f.b*v,m,n,k);
            }else if(type==2){
                line(i,l,r,C(1),f.b*f.a*u,m,n,k);
                line(j,l,r,C(v),f.b,m,n,k);
            }else if(type==3){
                line(i,l,r,C(v),f.b*f.a,m,n,k);
                line(j,l,r,C(u*v),f.b,m,n,k);
            }else{
                line(i,l,r,C(v),f.b*z,m,n,k);
                line(j,l,r,C(v),f.b,m,n,k);
            }
            set(i,j,d[l][r]*f.b*iz*(type==2?1:v));
        }
    }
    inline T a(int i,int j)const{return d[i][j].sq();}
    inline T s(int i,int j)const{return E[i]*E[j]*a(i,j);}
};
#include "v20np5fa_n4.hpp"
inline T single(const Point& h,int r){
    int i=r==1?2:1,j=r==3?2:3;
    T a=h.s(0,4),b=h.s(0,i),c=h.s(0,j),d=h.s(4,i),e=h.s(4,j),f=h.s(i,j);
    C sum=h.d[0][i]*h.d[j][4]+h.d[0][j]*h.d[i][4];
    T Z=-Engine::dot(sum,h.d[0][4]*h.d[i][j])*h.E[0]*h.E[4]*h.E[i]*h.E[j];
    return 2*n4(a,b,c,d,e,f,Z);
}
inline T both(const Point&h,const Chart&ch){
    int i=ch.i,j=ch.j,k=6-i-j;
    T a=h.s(0,4),b=h.s(0,k),c=h.s(4,k);
    T N=2*a*(a+b+c)+b*b+c*c;
    if(!ch.type)return 4*N;
    if(i>j)std::swap(i,j);
    int l=i-1,r=j+1;
    T mx=std::max(h.E[i],h.E[j]),u=h.E[i]/mx,v=h.E[j]/mx;
    T U=u*h.a(l,i)+v*h.a(l,j),V=u*h.a(r,i)+v*h.a(r,j);
    T t=u*v/(U*V),p=h.a(l,i)*h.a(j,r),m=t*p;
    C w=h.d[l][r]*h.d[i][j];
    T d=t*w.sq();
    T delta=-t*Engine::dot(h.d[l][i]*h.d[j][r]+h.d[l][j]*h.d[i][r],w);
    return 2*N*(d+2+delta-4*m+(delta*delta/w.sq())*p);
}
struct Res {T val=0,ln=0;};
// ln of the change in the angular upper scale only.  For either axis the
// ratio goes to one where the other radial variable vanishes.  Consequently
// the local correction has no second angular residue.
inline T cap(int mode,const Chart&ch,int b,const T*r,const Az&f){
    const bool xface=(b&12)==8;
    bool use=true;
    if(!ch.type){
        int a=(ch.i+(ch.side&1?1:4))%5,d=(ch.j+(ch.side&2?1:4))%5;
        use=xface?((a+1)%5==ch.j||(a+4)%5==ch.j):((d+1)%5==ch.i||(d+4)%5==ch.i);
    }else if(xface&&ch.type>=4)use=false;
    const T t=r[xface?3:2];
    T ans=0;
    if((mode&2048)&&use)ans=-log1p(t);
    if((mode&4096)&&use)ans+=T(1.64493406684822643647L)*t/((1+t)*(1+t));
    if(!xface&&(ch.type==3||ch.type==5))
        ans+=t<T(.2)?log1p(t+2*f.a.r*sqrt(t)):log((C(1)+f.a*sqrt(t)).sq());
    return ans*ch.rate[xface?2:3];
}
inline T anchor(T x,T y){
    if(x<=y)return 0;
    T r=1-y/x;r*=r;
    return x*r*r;
}
inline Res sample(T z,const Chart&ch,const T*v,T t,const Az&f,T cut,double*rec=nullptr,int mode=0,int flag=15){
    T r=v[0],s=v[1],x=v[2],y=v[3];
    T warp=1;
    if(mode&512){
        bool dx=ch.type<4,dy=true;
        if(!ch.type){
            int a=(ch.i+(ch.side&1?1:4))%5,b=(ch.j+(ch.side&2?1:4))%5;
            dx=(a+1)%5==ch.j||(a+4)%5==ch.j;
            dy=(b+1)%5==ch.i||(b+4)%5==ch.i;
        }
        const T u=dx?y:0,w=dy?x:0;
        const T A=1+(1-x)*u,B=1+(1-y)*w;
        warp=((1+u)*(1+w)-(1-x)*(1-y)*u*w)/(A*B);
        x/=A;y/=B;
    }
    if(!ch.type){
        if(ch.split==1)x*=y;
        if(ch.split==2)y*=x;
    }else{
        if(ch.split==1)s*=x;
        if(ch.split==2)x*=s;
        if(ch.split==3)s*=y;
        if(ch.split==4)y*=s;
        s*=r;
        if(ch.energy)std::swap(r,s);
    }
    if((mode&256)&&(ch.type==3||ch.type==5)){
        // In the R chart T_ij or T_jR is y/|1+xi|^2, not y.
        // Use the same triple radial unit on the left and right faces.
        const T a=(C(1)+f.a*sqrt(x)).sq();
        if(a<=1){
            const T c=a+(1-a)*y;
            warp*=1+(1-a)*y/c;
            y*=c;
        }else{
            const T dr=1/(1+(a-1)*y);
            warp*=dr;
            y*=a*dr;
        }
    }
    Point h;
    h.angular(ch,x,y,f,mode&128);
    h.jac*=warp;
    const int m=ch.m,n=ch.n,k=ch.k,i=ch.i,j=ch.j;
    T*E=h.E;
    E[k]=1;
    E[i]=2*r/((1-r)*(h.p[i].sq()+h.q[i].sq()));
    E[j]=2*s/((1-s)*(h.p[j].sq()+h.q[j].sq()));
    if(mode&8){
        for(int u:{i,j}){
            T g=h.p[u].sq()+h.q[u].sq();
            T c=(g-h.a(u,k))/((1-z)*g);
            E[u]/=1-c/(1+c*c);
        }
    }
    if(mode&2){
        int a=(i+(ch.side&1?1:4))%5,bb=(j+(ch.side&2?1:4))%5;
        if(ch.type){
            int l=((ch.side?j:i)+4)%5,right=((ch.side?i:j)+1)%5;
            a=ch.type==1||ch.type==2||ch.type==4?l:right;
            bb=ch.type==1||ch.type==4?l:right;
        }
        const T ell=-log1p(-z);
        auto sc=[&](int p)->T{
            if((mode&4)&&(p==0||p==4))return 1;
            if(p==m)return expm1(t*ell);
            if(p==n)return expm1((1-t)*ell);
            return 1;
        };
        if(!(mode&32)||(i!=0&&i!=4))E[i]*=sc(a);
        if(!(mode&32)||(j!=0&&j!=4))E[j]*=sc(bb);
    }
    T U=1+E[i]*h.a(m,i)+E[j]*h.a(m,j);
    T V=1+E[i]*h.a(n,i)+E[j]*h.a(n,j);
    T uv=U*V;
    T b=(mode&64)?0:(1-z)*cut*uv;
    if(b>=1)return {};
    T W=h.s(k,i)+h.s(k,j)+h.s(i,j);
    T delta=z-W/uv;
    if(delta<=0)return {};
    T ar=log1p(delta/(1-z));
    E[m]=V*expm1(t*ar);
    E[n]=U*expm1((1-t)*ar);
    T H=z*uv*(1+delta/(1-z));
    T w=anchor(1,b);
    T den=w+anchor(E[i]*E[i]*h.a(m,i)*h.a(n,i),b)+anchor(E[j]*E[j]*h.a(m,j)*h.a(n,j),b);
    if((mode&64)&&!(mode&8192))den=1+E[i]*sqrt(h.a(m,i)*h.a(n,i))+E[j]*sqrt(h.a(m,j)*h.a(n,j));
    T wt=ar/(2*(1-z)*z*z)*h.jac*ch.ref*w/(den*(1-r)*(1-s));
    T a=h.s(0,4);
    T ln=log(h.s(0,1))+log(h.s(1,2))+log(h.s(2,3))+log(h.s(3,4))-log(a)-3*log(H);
    T amp;
    bool left=!(flag&1),right=!(flag&2);
    if(ch.type){
        right=right||left||(ch.split==1&&!(flag&4))||(ch.split==3&&!(flag&8));
        if(ch.energy)std::swap(left,right);
    }
    if((mode&16)&&(left||right)){
        amp=left&&right?both(h,ch):single(h,left?i:j);
    }else{
        Engine g(h.p,h.q,h.d,E);
        amp=g.value();
    }
    if(rec){
        rec[0]=wt;rec[1]=H;rec[2]=a;rec[3]=amp;
        for(int l=0;l<5;l++){
            rec[4+5*l]=h.p[l].r;rec[5+5*l]=h.p[l].i;
            rec[6+5*l]=h.q[l].r;rec[7+5*l]=h.q[l].i;rec[8+5*l]=E[l];
        }
        int h0=29;
        for(int l=0;l<5;l++)for(int a=l+1;a<5;a++){
            rec[h0++]=h.d[l][a].r;rec[h0++]=h.d[l][a].i;
        }
    }
    return {wt*(a/H)*(amp/H/H),ln};
}
API void farecords(double z,const Chart*ch,int n,const double*x,double*out,double cut,int mode){
    for(int i=0;i<n;i++,x+=7,out+=51){
        T v[]={T(x[0]),T(x[1]),T(x[2]),T(x[3])};
        auto q=sample(z,*ch,v,x[4],Az(mode&128?0:ch->type,x[5],x[6]),cut,out+2,mode);
        out[0]=q.val;out[1]=q.ln;
    }
}
API void fasum(double z,const Chart*charts,int m,int n,const double*x,double*out,
               double tiny,double power,double cut,int mode,int split){
    T logtiny=log(T(tiny));
    for(int i=0;i<n;i++,x+=7,out+=split?80:5){
        T r[4],lr[4],fac[4];
        for(int j=0;j<4;j++){
            T v=x[j];
            r[j]=std::pow(v,T(power));fac[j]=power/v;
            if((mode&1)&&j<2){
                T w=1-v,h=r[j]+w*w;
                r[j]/=h;fac[j]=w*(power*w/v+2)/h;
            }
            lr[j]=log(r[j]);
        }
        const T t=x[4];
        const Az dirs[3]={Az(0,x[5],x[6]),Az(1,x[5],x[6]),Az(4,x[5],x[6])};
        long double ans[80]={};
        for(int k=0;k<m;k++){
            const auto &ch=charts[k];
            const auto& a=dirs[mode&128?0:ch.type>=4?2:ch.type>0?1:0];
            const int mask=ch.active;
            for(int f=mask;;f=(f-1)&mask){
                int flag=f|(15^mask);
                T val[4],extra=0;
                for(int l=0;l<4;l++){
                    bool use=flag>>l&1;
                    val[l]=use?r[l]:T(tiny);
                    if(!use)extra-=ch.rate[l]*logtiny;
                }
                const auto p=sample(z,ch,val,t,a,cut,nullptr,mode,flag);
                if(p.val)for(int b=flag;b<16;b=(b+1)|flag){
                    if((mode&1024)&&b<12&&(b<4||(b&12)!=(flag&12)))continue;
                    long double h=p.val,L=p.ln+extra;
                    for(int l=0;l<4;l++){
                        if(b>>l&1){
                            h*=fac[l];
                            if(!(flag>>l&1))L+=ch.rate[l]*lr[l];
                        }else h/=ch.rate[l];
                    }
                    if(__builtin_parity(unsigned(flag^b)))h=-h;
                    int j=__builtin_popcount(unsigned(b)),o=split?5*b:0;
                    if((mode&1024)&&b<12){
                        const long double v=cap(mode,ch,b,r,a);
                        h*=-v;
                        ans[o+j+1]+=h;
                        if(j<3)ans[o+j+2]+=h*(L+v/2);
                        if(j<2)ans[o+j+3]+=h*(L*(L+v)/2+v*v/6);
                        continue;
                    }
                    for(int q=j;q<=4;q++){
                        ans[o+q]+=h;
                        h*=L/(q-j+1);
                    }
                }
                if(!f)break;
            }
        }
        for(int j=0;j<(split?80:5);j++)out[j]=ans[j];
    }
}
}
