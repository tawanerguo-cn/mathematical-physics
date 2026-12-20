// Three-mode Horner contraction. The same compact support supplies both precisions.
#include <cstdlib>
#include <vector>
#include <cmath>
#include <quadmath.h>
template<typename F>
void contract(int n,const double *xx,const int *shape,int length,const int *offset,const char **coef,
              const int *scale,const char *den,double *out){
    const int A=shape[0],B=shape[1],C=shape[2];
    std::vector<F> p(A*B*C,F(0)),r(B*C),v(C);
    F norm=F(strtoflt128(den,nullptr));
    for(int j=0;j<length;j++){
        p[offset[j]]=F(scalbnq(strtoflt128(coef[j],nullptr),-scale[j]))/norm;
    }
    for(int i=0;i<n;i++){
        F x=F(xx[i]);
        for(int j=0;j<B*C;j++){
            F f=p[(A-1)*B*C+j];
            for(int k=A-2;k>=0;k--)f=x*f+p[k*B*C+j];
            r[j]=f;
        }
        for(int j=0;j<n;j++){
            F y=F(xx[n+j]);
            for(int l=0;l<C;l++){
                F f=r[(B-1)*C+l];
                for(int k=B-2;k>=0;k--)f=y*f+r[k*C+l];
                v[l]=f;
            }
            for(int h=0;h<n;h++){
                F z=F(xx[2*n+h]);
                F f=v[C-1];for(int k=C-2;k>=0;k--)f=z*f+v[k];
                *out++=double(f);
            }
        }
    }
}
extern "C" __attribute__((visibility("default"))) void contract3(int quad,int n,const double *xx,const int *shape,int length,
                                   const int *offset,const char **coef,const int *scale,const char *den,double *out){
   if(quad)contract<__float128>(n,xx,shape,length,offset,coef,scale,den,out);
   else contract<long double>(n,xx,shape,length,offset,coef,scale,den,out);
}
