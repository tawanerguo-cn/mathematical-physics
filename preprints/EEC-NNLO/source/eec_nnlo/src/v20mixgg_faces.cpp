// Codimension-two faces at fixed z. beta=t=0, lambda finite, and analytic
// correction converting soft j from the Abelian four-parton regulator.
#include "v20mixgg.cpp"
extern "C" void faces(int n,const double *u,double *out,double zz,double small){
    using namespace mixgg;
    const T z=zz,tiny=small;
    for(int k=0;k<n;k++,u+=3,out+=6){
        const T w=u[0],t=std::min(w,1-w),m=2*t;
        const T y=smooth(T(u[1])),dy=jac(T(u[1]))/y;
        const T xmax=(w<=z/(1+z))?1:(z-w)/(t*(z+std::sqrt((1-z)*((1+z)*w-z)/(1-w))));
        const double a[7]={0,0,0,0,u[2],0,0};
        Shape x(a,z,tiny,0);
        for(int j=0;j<2;j++){
            const int sec=(w<=T(.5)?0:2)+j;
            const T rb=j?1:2,scale=j?xmax:1,ratio=j?t/(1-t):t;
            x.edge.dir=C(-4,0);
            const Node s=x.gamma(sec,m,tiny,tiny,true);
            const T v1=x.gamma(sec,m,tiny,scale*y,true).f;
            x.edge.dir=C(0,-4);
            const T v2=x.gamma(sec,m,tiny,scale*y,true).f;
            const T dG=s.log-std::log(16*ratio);
            out[j]=double(s.f/(4*rb*t));
            out[2+j]=double(s.f*((1/rb-1)*dG+std::log(ratio)/rb)/(4*t));
            out[4+j]=double((((v1+v2)/2-s.f)*dy+s.f*std::log(scale))/(2*rb*t));
        }
    }
}
