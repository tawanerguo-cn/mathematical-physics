// Conditional Haar integral. The finite part retains each ring logarithm.
#include "v20mixspin.hpp"
#include <cmath>
#include <algorithm>
#include <array>
namespace sphere {
using std::sqrt;using std::log;using std::sin;using std::cos;
#ifdef EXTENDED
using T=long double;
#else
using T=double;
#endif
using C=purespin::detail::C<T>;
constexpr T pi=3.1415926535897932384626433832795L;
inline C cis(T a){return C(cos(a),sin(a));}
inline T sq(T a){return a*a;}
inline T major(T p,int m){
    // I_p(m,m)=p^m sum_{k=0}^{m-1} C(m-1+k,k) (1-p)^k
    T q=p,term=1,b=1;
    for(int k=1;k<m;k++){
        q*=p;
        term*=T(m-1+k)*(1-p)/k;
        b+=term;
    }
    return q*b;
}
using Col=std::array<T,3>;
struct Ring{
    Col n,d;
    T shift,coef;
};
struct Shape {
    T Z,A,B,H,root,bar,L;
    T u[3],p[3];
    int count=0,id[4];
    Ring rings[4];
    bool abelian,linear,mobius;
    Shape(const double*arg,int mode=0):abelian(mode&4),linear(mode&8),mobius(mode&16){
        Z=arg[0];A=arg[1];B=arg[2];H=A*B+A+B+Z;
        root=sqrt(Z);bar=sqrt(1-Z);L=log(H)*3;
        for(int i=0;i<3;i++){u[i]=arg[3+i];p[i]=sqrt(u[i]);}
        for(int h=0;h<4;h++){
            Ring &b=rings[h];
            const int k=h%3;
            const T e=sqrt(1-u[k]);
            b.shift=h==3?0:-bar*p[k]/(root*e);b.coef=Z*(1-u[k]);
            if(h==3)b.n={0,-p[2]/e,p[1]/e};
            else for(int i=0;i<3;i++)b.n[i]=((i==h?1:0)-p[k]*p[i])/e;
            for(int i=0;i<3;i++)b.d[i]=p[(i+1)%3]*b.n[(i+2)%3]-p[(i+2)%3]*b.n[(i+1)%3];
            if(h==3?(!abelian||!count):u[h]<Z)id[count++]=h;
        }
    }
    // s=|x-shift|^2 / R^2=t^2. beta=1 on h=0,3 and 1/2 on h=1,2.
    void eval(int h,const T& t,const C& angle,const C& phase,T& out,T& ln,bool alternate=false,int mult=0)const{
        if(t==0&&!abelian&&(h==1||h==2)){out=ln=0;return;}
        const Ring &b=rings[h];
        T t0=b.shift*angle.r,w=1-b.shift*b.shift;
        const T g=sqrt(w+t0*t0),R=t0<0?g-t0:w/(g+t0);
        T R2=sq(R),jac=R2;
        C x=C(b.shift)+angle*(R*t);
        C y=phase*sqrt((1-t)*(w+R2*t)),dir=angle;
        if(mobius&&h!=3){
            const C den=C(1)+angle*(b.shift*t);
            const T d=den.sq(); const C inv=den.cc()*(1/d);
            x=(C(b.shift)+angle*t)*inv;
            y=phase*inv*sqrt(w*(1-t*t));
            dir=angle*inv*sqrt(d);
            R2=sq(w)/d;jac=R2/d;
        }
        const T scale=b.coef*R2;
        C col[3];
        T v[3],s[3],c[3];
        for(int k=0;k<3;k++){
            if(k==h){
                col[k]=dir*(t*sqrt(scale));v[k]=sq(t)*scale;
                s[k]=dir.i;c[k]=dir.r;
            }else{
                col[k]=C(p[k]*bar)+(x*b.n[k]+y*b.d[k])*root;
                v[k]=col[k].sq();
                if(v[k]==0){out=ln=0;return;}
                s[k]=col[k].i/sqrt(v[k]);c[k]=col[k].r/sqrt(v[k]);
            }
        }
        const C delta=h==3?angle*(t*sqrt(scale)):col[2]*p[1]-col[1]*p[2];
        const T K=delta.sq();
        if(!abelian&&K==0&&h!=3){out=ln=0;return;}
        const T N=abelian?purespin::tree(A,B,u,v,c,s):t==0&&h==3?
          mixspin::tree_limit(A,B,u,v,c,s,angle.r,angle.i):
          mixspin::tree(A,B,u,v,c,s,delta.r,delta.i);
        auto power=[&](int k,T x){return linear&&k!=3?x:x*x;};
        T weight=1;
        for(int l=0;l<count;l++)if(id[l]!=h){
            const int j=id[l];
            weight+=power(h,R2*t*t)/power(j,(j==3?K:v[j])/rings[j].coef)*(alternate?T(j+1)/(h+1):T(1));
        }
        if(mult&&count>1){
            T e[4],w[4]={};
            w[id[0]]=1;
            for(int l=0;l<count;l++){
                const int k=id[l];
                e[k]=power(k,(k==3?K:v[k])/rings[k].coef);
                for(int j=0;j<l;j++){
                    const int i=id[j];
                    const T z=1/(e[k]+e[i]);
                    w[k]+=w[i]*major(e[i]*z,mult);
                    w[i]*=major(e[k]*z,mult);
                }
            }
            if(w[h]==0){out=ln=0;return;}
            weight=1/w[h];
        }
        if(h!=3)v[h]=scale;
        const T pref=abelian?u[0]*u[1]*u[2]*v[0]*v[1]*v[2]:
              u[0]*v[0]*sqrt(u[1]*u[2]*v[1]*v[2])*(h==3?scale:K);
        out=jac*N/(pref*weight);
        if(!abelian&&(h==1||h==2))out*=t;
        ln=log(pref)-L;
    }
};
}
extern "C" void angular(int n,const double *arg,const double* input,double* ans,int pure){
    using namespace sphere;
    Shape a(arg,pure?4:0);
    for(int i=0;i<n;i++,input+=4,ans+=2){
        const int h=int(input[0]);T f,l;
        const C angle=cis(input[2]*2*pi),phase=cis(input[3]*2*pi);
        const T t=input[1];
        a.eval(h,t,angle,phase,f,l);
        ans[0]=f;ans[1]=l;
    }
}
// t is the radius if method=0 or its square for a centred circle if method=1.
// Angular modes are averaged on a quincunx lattice with conjugation folding.
extern "C" void integrate(int n,int m,const double*arg,const double*grid,double*ans,int method){
    using namespace sphere;
    const Shape a(arg,method);
    for(int i=0;i<a.count;i++){
        const int h=a.id[i];
        const T beta=a.abelian||h==0||h==3?1:T(.5);
        const bool smooth=a.abelian&&h==3;
        const bool centered=(method&1)&&(h==3||a.mobius);
        long double f[4]={};
        for(int j=0;j<m;j++){
            const C u=cis((T(j)+T(.5))*pi/m);
            for(int k=0;k<m;k++){
                const C v=cis((T(2*k)+T((j&1)+.5))*pi/m);
                T x0=0,l=0;
                if(!smooth)a.eval(h,0,u,v,x0,l);
                f[0]+=x0/beta;f[1]+=x0*l/beta;
                for(int l=0;l<n;l++){
                    const T t=grid[2*l],w=grid[2*l+1];
                    T x,q;a.eval(h,centered?sqrt(t):t,u,v,x,q,method&2);
                    f[2]+=smooth?x*w*(centered?1:2*t):(x-x0)*(centered?1:2)*w/t;
                    f[3]+=x*w;
                }
            }
        }
        for(int l=0;l<4;l++)ans[4*h+l]=double(f[l]/(m*m));
    }
}
// Mellin interpolation. Weights have indices (ring, radial node, order).
extern "C" void moments(int n,int m,const double*arg,const double*grid,const double*wg,
                        double*ans,int method,int mult){
    using namespace sphere;
    const Shape a(arg,method);
    for(int side=0;side<a.count;side++){
        const int h=a.id[side];
        const bool centered=(method&1)&&(h==3||a.mobius);
        long double accum[5]={};
        for(int l=0;l<n;l++){
            const T radial=grid[2*l];
            const T t=centered?sqrt(radial):radial;
            long double b[5]={};
            for(int j=0;j<m;j++){
                C u=cis((T(j)+T(.5))*pi/m);
                for(int k=0;k<m;k++){
                    C v=cis((T(2*k)+T((j&1)+.5))*pi/m);
                    T x,q;a.eval(h,t,u,v,x,q,method&2,mult);
                    for(int z=0;z<5;z++){
                        b[z]+=x;
                        x*=q/(z+1);
                    }
                }
            }
            const double*w=wg+(h*n+l)*5;
            for(int i=0;i<5;i++)for(int j=0;j<=i;j++)accum[i]+=w[j]*b[i-j];
        }
        for(int i=0;i<5;i++)ans[5*h+i]=double(accum[i]/(m*m));
    }
}
