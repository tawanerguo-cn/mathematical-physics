// The complete C-sphere projector for the three R_P channels.
// Coordinates are unscaled P, L, w, K_x, K_y, K_z; C only needed in raw mode.
#include <cmath>
#include <algorithm>
#include <quadmath.h>
#include <cassert>
namespace sp {
using quad=__float128;
template<class T> T rt(T x){return std::sqrt(x);}
template<class T> T ln(T x){return std::log(x);}
template<> quad rt(quad x){return sqrtq(x);}
template<> quad ln(quad x){return logq(x);}
template<class T> T ab(T x){return x>0?x:-x;}
template<class T> T pd(T x,int n){T y=1;for(int j=0;j<n;j++)y*=x;return y;}
template<class T> struct Cx{
    T a,b;
    Cx(T x=0,T y=0):a(x),b(y){}
    Cx operator+(Cx y)const{return {a+y.a,b+y.b};}
    Cx operator-(Cx y)const{return {a-y.a,b-y.b};}
    Cx operator*(Cx y)const{return {a*y.a-b*y.b,a*y.b+b*y.a};}
    Cx operator*(T y)const{return {a*y,b*y};}
    Cx bar()const{return {a,-b};}
    Cx operator/(Cx y)const{return ((*this)*y.bar())*(1/(y.a*y.a+y.b*y.b));}
};
template<class T> struct V{
    T x,y,z;
    V operator+(V a)const{return {x+a.x,y+a.y,z+a.z};}
    V operator-(V a)const{return {x-a.x,y-a.y,z-a.z};}
    V operator*(T a)const{return {x*a,y*a,z*a};}
    T dot(V a)const{return x*a.x+y*a.y+z*a.z;}
    V cross(V a)const{return {y*a.z-z*a.y,z*a.x-x*a.z,x*a.y-y*a.x};}
    T sq()const{return dot(*this);}
    V unit()const{return (*this)*(1/rt(sq()));}
};
template<class T> struct Pnt{
    V<T> x,y;
    Cx<T> dot(V<T> a)const{return {a.dot(x),a.dot(y)};}
};
template<class T> struct Form{
    T a;
    V<T> b;
    Form operator+(Form o)const{return {a+o.a,b+o.b};}
    Form operator*(T k)const{return {a*k,b*k};}
    Cx<T> at(Pnt<T> p)const{return p.dot(b)+a;}
};
struct Graph{
    int nv,nr,ni;
    int id[20],name[20],deg[20],null[20];
    const int (*vec)[16],(*row)[9],(*mon)[5];
};
#include "v20singreal_tab.hpp"
template<class T> struct Event{
    using Vec=V<T>;
    T scale;
    Form<T> s[16];
    void init(T z,const double *u,const Vec* axis=nullptr){
        T P=u[0],L=u[1],w=u[2],v=1-w;
        T H=1-P,D=rt(1-z*H),e=1-L*L,Z=z*P/(1-z+z*P);
        Vec A{0,0,1},B{2*rt(Z*(1-Z)),0,1-2*Z},K=Vec{T(u[3]),T(u[4]),T(u[5])}.unit();
        if(axis)K=*axis;
        T r=1/(w+D*v),t=1/(v+D*w),U=D*H*w*t,W=D*H*v*r,S=z*H*H*w*v*r*t;
        scale=pd(H,5)*P*e*w*w*v*v*pd(r*t,3)/128;
        auto leg=[&](Vec X,T a,int j,int h){
            T b=K.dot(X),q=e*(X-K).sq()/4;
            Vec c=(X-K*b)*L+K*(b+q);
            s[j]={a*(1-q)/2,c*(-a/2)};s[j+1]={a*(1-q)/2,c*(a/2)};
            s[j+2]={a*q,{}};
            s[h]={a/2,X*(-a/2)};s[h+1]={a/2,X*(a/2)};
        };
        leg(A,U,1,11);leg(B,W,4,13);
        s[0]=s[10]={S,{}};s[7]={P*L*L,{}};s[15]={P,{}};
        s[8]={P*e/2,K*(-P*e/2)};s[9]={P*e/2,K*(P*e/2)};
    }
};
template<class T> struct Projector{
    using C=Cx<T>;using Vec=V<T>;using Pt=Pnt<T>;
    const Graph&g;
    Form<T> f[150]{};
    struct Term{int m;T a;};
    Term terms[70]{};
    struct Single{
        T r,d;
        Vec n,u,v;
        C a[4];T cancelled;
    } s[20]{};
    struct Pair{int i,j;T a;Vec b;};
    Pair pairs[80]{};
    int np=0;T extra=0,loss=0;
    Projector(const Graph&G,const Event<T>&evt,T w):g(G){
        for(int i=0;i<g.nv;i++)for(int j=0;j<16;j++)if(int h=g.vec[i][j])f[i]=f[i]+evt.s[j]*T(h);
        for(int i=0;i<g.nr;i++){
            T a=1;
            for(int j=3;j<9;j++)a*=f[g.row[i][j]].a;
            terms[i]={g.row[i][2],w/a};
        }
        for(int i=0;i<g.ni;i++){
            auto& h=s[i];auto l=f[g.id[i]];
            h.r=g.null[i]?T(1):rt(l.b.sq())/l.a;
            h.d=(1-h.r)*(1+h.r);
            h.n=l.b.unit()*T(-1);
            h.u=h.n.cross({T(41),T(23),T(59)}).unit();
            h.v=h.n.cross(h.u);
        }
    }
    // Each requested factor is omitted from the reciprocal, even exactly on a pole.
    C eval(Pt p,int request)const{
        C y[150],l[20];
        for(int i=0;i<g.nv;i++)y[i]=f[i].at(p);
        for(int i=0;i<g.ni;i++)l[i]=C(1)-p.dot(s[i].n)*s[i].r;
        C sum;
        for(int h=0;h<g.nr;h++){
            int m=terms[h].m;
            if((m&request)!=request)continue;
            C num;
            for(int j=g.row[h][0];j<g.row[h][1];j++){
                const int *k=g.mon[j];
                num=num+(y[k[1]]*y[k[2]])*(y[k[3]]*y[k[4]])*T(k[0]);
            }
            C d(1);
            for(m^=request;m;m&=m-1)d=d*l[__builtin_ctz(m)];
            sum=sum+(num/d)*terms[h].a;
        }
        return sum;
    }
    void coupled(int i,int j){
        if((g.name[i]&51)==(g.name[j]&51))return; // antipodal pair
        int mask=(1<<i)|(1<<j);
        bool any=false;
        for(int h=0;h<g.nr;h++)if((terms[h].m&mask)==mask){any=true;break;}
        if(!any)return;
        auto &x=s[i],&y=s[j];
        Vec normal=x.n.cross(y.n);
        T nr=normal.sq();
        Vec q=(y.n.cross(normal)*(1/x.r)+normal.cross(x.n)*(1/y.r))*(1/nr);
        Vec b=normal*rt((q.sq()-1)/nr);
        C c=eval({q,b},mask);
        pairs[np++]={i,j,c.a,b*(c.b/b.sq())};
        T D=1-x.r*y.r*x.n.dot(y.n),J;
        if(g.null[i]&&g.null[j])J=ln(D/2)/D;
        else if(g.null[i]||g.null[j])J=ln(D/rt(g.null[i]?y.d:x.d))/D;
        else{
            T R=rt(D*D-x.d*y.d);
            J=ln((D+R)/rt(x.d*y.d))/R;
        }
        if(g.null[i])x.cancelled+=c.a/D;
        if(g.null[j])y.cancelled+=c.a/D;
        extra+=c.a*J;
    }
    static C rot(int n,int j){
        j%=n;
        if(!j)return C(1);
        if(n==2)return C(-1);
        if(n==3)return C(T(-.5),rt(T(3))*(j==1?T(.5):T(-.5)));
        if(j==2)return C(-1);
        return C(0,j==1?1:-1);
    }
    void single(int i){
        auto &h=s[i];int m=g.deg[i]+1;
        T d=h.d/4;
        C four[4];
        for(int t=0;t<m;t++){
            C v=rot(m,t);
            Pt p{(h.n+(h.u*v.a-h.v*v.b)*(1-d))*(1/h.r),(h.u*v.b+h.v*v.a)*((1+d)/h.r)};
            C z=eval(p,1<<i);
            for(int j=0;j<np;j++){
                auto &b=pairs[j];
                if(b.i==i||b.j==i){
                    auto&other=s[b.i^b.j^i];
                    z=z-(p.dot(b.b)+b.a)/(C(1)-p.dot(other.n)*other.r);
                }
            }
            for(int k=0;k<m;k++)four[k]=four[k]+z*rot(m,k*t).bar();
        }
        h.a[0]=four[0]*(T(1)/m);
        loss+=ab(h.a[0].b);
        for(int k=1;k<m;k++){
            h.a[k]=(four[k]-four[m-k].bar()*pd(-d,m-k))*(1/(m*(1-pd(-d,m))));
        }
        if(g.null[i])loss+=ab(h.a[0].a+h.cancelled);
        else extra+=h.a[0].a*ln((1+h.r)/(1-h.r))/(2*h.r);
    }
    T polynomial(Vec p){
        T a=eval({p,{}},0).a,l[20];
        for(int i=0;i<g.ni;i++){
            auto &h=s[i];
            l[i]=1-h.r*p.dot(h.n);
            C w=C(p.dot(h.u),-p.dot(h.v))*(h.r/2),t=w;
            T u=h.a[0].a;
            for(int k=1;k<=g.deg[i];k++,t=t*w)u+=2*(h.a[k]*t).a;
            a-=u/l[i];
        }
        for(int j=0;j<np;j++){
            auto &b=pairs[j];
            a-=(b.a+p.dot(b.b))/(l[b.i]*l[b.j]);
        }
        return a;
    }
    T project(bool verify){
        for(int i=0;i<g.ni;i++)for(int j=i+1;j<g.ni;j++)coupled(i,j);
        for(int i=0;i<g.ni;i++)single(i);
        T v=0,h=0,a=1/rt(T(3));
        for(int i:{-1,1})for(int j:{-1,1}){
            Vec u={i*a,j*a,i*j*a};
            v+=polynomial(u);
            if(verify)h+=polynomial(u*T(-1));
        }
        if(verify)loss+=ab(v-h)/4;
        return extra+v/4;
    }
};
template<class T> void run(double z,const double* u,double*out,bool raw,bool verify){
    Event<T> e;e.init(T(z),u);
    int j=0;
    for(const Graph*g:{&g0,&g1,&g2}){
        Projector<T> v(*g,e,e.scale*(j?4:2));
        if(raw)out[j]=double(v.eval({{T(u[6]),T(u[7]),T(u[8])},{}},0).a);
        else out[j]=double(v.project(verify));
        out[j+3]=double(v.loss);
        j++;
    }
}
extern "C" void sphere_batch(int m,double z,const double *p,double*out,int mode,double tol){
    for(int i=0;i<m;i++,p+=9,out+=7){
        int prec=mode&3;bool verify=mode&4,raw=mode&8;
        for(;;){
            if(prec==0)run<double>(z,p,out,raw,verify);
            if(prec==1)run<long double>(z,p,out,raw,verify);
            if(prec==2)run<quad>(z,p,out,raw,verify);
            out[6]=prec;
            if(tol<=0||prec>=2||((out[3]+out[4]+out[5])<tol&&std::isfinite(out[0]+out[1]+out[2])))break;
            prec++;
        }
    }
}
}
