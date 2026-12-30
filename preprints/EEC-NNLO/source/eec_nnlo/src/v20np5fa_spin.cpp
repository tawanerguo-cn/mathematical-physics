#include "v20np5fa_spin.hpp"
#ifdef _WIN32
#define API extern "C" __declspec(dllexport)
#else
#define API extern "C"
#endif
template<class T> void run(int n,const double *z,double *o){
    using K=ordered5::Kernel<T>;using C=typename K::C;
    for(int k=0;k<n;k++,z+=45){
        C p[5],q[5],d[5][5];T e[5];
        for(int i=0;i<5;i++){
            p[i]={z[5*i],z[5*i+1]};
            q[i]={z[5*i+2],z[5*i+3]};
            e[i]=z[5*i+4];
        }
        int a=25;
        for(int i=0;i<5;i++)for(int j=i+1;j<5;j++){
            d[i][j]={z[a],z[a+1]};a+=2;
        }
        K engine(p,q,d,e);
        o[k]=engine.value();
    }
}
API void spin(int n,const double*z,double *o,int prec){
    if(prec)run<long double>(n,z,o);
    else run<double>(n,z,o);
}
