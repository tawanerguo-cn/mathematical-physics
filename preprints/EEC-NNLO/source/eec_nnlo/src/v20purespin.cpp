#include "v20purespin_reference.hpp"
template<class T,bool shortform>
void run(int n,const double* p,double *out){
    for(int j=0;j<n;j++,p+=14){
        T v[14];for(int k=0;k<14;k++)v[k]=T(p[k]);
        out[j]=double(shortform?purespin::tree(v[0],v[1],v+2,v+5,v+8,v+11):purespin::recursive(v[0],v[1],v+2,v+5,v+8,v+11));
    }
}
extern "C" void batch(int n,const double *p,double *out,int prec){
    if(prec==3)run<long double,true>(n,p,out);else if(prec==2)run<double,true>(n,p,out);else if(prec)run<long double,false>(n,p,out);else run<double,false>(n,p,out);
}
