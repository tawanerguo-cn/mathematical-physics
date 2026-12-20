#include "v20mixspin.hpp"
template<class T> void run(int n,const double* x,double* out,int step){
    for(int i=0;i<n;i++,x+=step){
        T a[17];
        for(int j=0;j<step;j++)a[j]=x[j];
        out[i]=step==14?mixspin::tree(a[0],a[1],a+2,a+5,a+8,a+11):
            step==17?mixspin::tree_limit(a[0],a[1],a+2,a+5,a+8,a+11,a[14],a[15]):
            mixspin::tree(a[0],a[1],a+2,a+5,a+8,a+11,a[14],a[15]);
    }
}
extern "C" __declspec(dllexport) void batch(int n,const double* x,double* out,int mode,int step){
    if(mode)run<long double>(n,x,out,step);else run<double>(n,x,out,step);
}
