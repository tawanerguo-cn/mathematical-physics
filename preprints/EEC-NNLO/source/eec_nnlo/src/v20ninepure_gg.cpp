// GG high-UV sectors. Transform dU/U dV/V on UV>(1-z)/5
// to the unit square with logarithmic coordinates; no events discarded.
#include "v20puregg.cpp"
namespace gg {
inline V highlog(const double *u,const Angular &a,int sec,T tiny,T power) {
    const T L=logl(5/(1-target)),U=std::exp(-L*(1-u[2])),Q=std::exp(-L*u[2]*(1-u[3]));
    const T weight=(1-low(U*Q))*L*L*u[2];
    if(!weight)return {};
    V y[4]={};
    T x[4]={powl(u[0],power),powl(u[1],power),U,Q},dx[2]={power/u[0],power/u[1]};
    for(int k=0;k<4;k++){
        if(k==3&&sec==6)continue;
        T v[4]={(k&1)?tiny:x[0],(k&2)?tiny:x[1],U,Q};
        y[k]=series(calc(a,sec,v,0));
    }
    return reduce(y,2,x,dx,1,weight);
}
}
#ifdef _WIN32
#define EXP __declspec(dllexport)
#else
#define EXP
#endif
extern "C" EXP void gglog(double z,int n,const double *u,double *out,double tiny){
    gg::target=z;
    for(int i=0;i<n;i++,u+=7,out+=16){
        gg::Angular a(u+4);
        for(int j=0;j<4;j++){
            gg::V y=j<2?gg::boosted(u,a,j,tiny,2):gg::highlog(u,a,j+4,tiny,2);
            for(int k=0;k<4;k++)out[4*j+k]=double(y[k]);
        }
    }
}
