// Truncated local series. Operators are on coefficients, not values on an orbit.
#include <cmath>
namespace sp {
constexpr int N=12;
struct Jet{
    double a[N+1];
    Jet(double x=0):a{}{a[0]=x;}
    double operator[](int i)const{return a[i];}
    Jet operator-()const{Jet b;for(int i=0;i<=N;i++)b.a[i]=-a[i];return b;}
    Jet& operator+=(const Jet& b){for(int i=0;i<=N;i++)a[i]+=b.a[i];return *this;}
    Jet& operator-=(const Jet& b){for(int i=0;i<=N;i++)a[i]-=b.a[i];return *this;}
    friend Jet operator+(Jet x,const Jet& y){return x+=y;}
    friend Jet operator-(Jet x,const Jet& y){return x-=y;}
    friend Jet operator*(const Jet& x,const Jet& y){
        Jet z;for(int i=0;i<=N;i++)for(int j=0;j<=N-i;j++)z.a[i+j]+=x[i]*y[j];return z;
    }
    Jet& operator*=(const Jet& b){return *this=*this*b;}
    friend Jet operator/(Jet x,const Jet& y){
        for(int i=0;i<=N;i++){
            for(int j=1;j<=i;j++)x.a[i]-=x[i-j]*y[j];
            x.a[i]/=y[0];
        }
        return x;
    }
    friend bool operator>(const Jet& x,const Jet& y){return x.a[0]>y.a[0];}
};
inline Jet rt(const Jet& x){
    Jet y(std::sqrt(x[0]));
    for(int i=1;i<=N;i++){
        double s=x[i];for(int j=1;j<i;j++)s-=y[i-j]*y[j];
        y.a[i]=s/(2*y[0]);
    }
    return y;
}
inline Jet ln(const Jet& x){
    Jet d;for(int i=1;i<=N;i++)d.a[i-1]=i*x[i];
    d=d/x;
    Jet y(std::log(x[0]));
    for(int i=1;i<=N;i++)y.a[i]=d[i-1]/i;
    return y;
}
}
#include "v20singreal.cpp"
namespace sp {
extern "C" void jet_batch(int m,double z,const double *p,double*out,int weighted){
    for(int i=0;i<m;i++,p+=6,out+=42){
        double y=p[3];
        Jet P=p[0],R=rt(z*P/(1-z+z*P)),T=rt(1-R*R),s=rt(Jet(1-y*y)),h=rt(1-T*T*y*y);
        Jet t(p[4]);t.a[1]=p[5];
        Jet den=1-2*t+2*t*t,x=(1-2*t)/den,j=2*t*(1-t)/den;
        Jet d=-y*(h-T*s*x),e=T*y*y+h*s*x;
        V<Jet> K={-d*T+e*R,s*j,d*R+e*T};
        Event<Jet> evt;evt.init(z,p,&K);
        Jet wt=2/(den*3.14159265358979323846);
        if(weighted)wt=wt*(1-T*s*x/h);
        int k=0;
        for(const Graph*g:{&g0,&g1,&g2}){
            Projector<Jet> v(*g,evt,evt.scale*(k?4:2));
            Jet res=v.project(false)*wt;
            for(int t=0;t<=N;t++)out[14*k+t]=res[t];
            out[14*k+13]=v.loss[0];k++;
        }
    }
}
}
