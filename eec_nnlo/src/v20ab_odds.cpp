// Exact Pascal transforms of integer polynomials into odds coordinates.
// The Python caller checks that every intermediate fits this signed width.
#include <cstdint>
#include <cmath>
#include <cstdio>
#include <cstdlib>
using U=uint64_t;
template<int N> struct Int {
    U digit[N];
    inline void add(const Int& v) {
        unsigned __int128 carry=0;
        for(int i=0;i<N;i++){
            carry+=(unsigned __int128)digit[i]+v.digit[i];
            digit[i]=static_cast<U>(carry);
            carry>>=64;
        }
    }
    double real() const {
        U sign=digit[N-1]>>63, neg=0-sign;
        long double sum=0;
        for(int j=N-1;j>=0;j--)sum=std::ldexp(sum,64)+(digit[j]^neg);
        return sign?double(-1-sum):double(sum);
    }
};
template<int N>
void run(const int *dim,int mask,void *p,double *dst) {
    auto *data=static_cast<Int<N> *>(p);
    int total=dim[0]*dim[1]*dim[2]*dim[3],stride=1;
    for(int i=3;i>=0;i--) {
        int n=dim[i];
        if(mask&(1<<i)) {
            for(int lo=0;lo<total;lo+=stride*n) {
                for(int j=1;j<n;j++) {
                    for(int k=lo+(j+1)*stride-1;k>=lo+stride;k--) data[k].add(data[k-stride]);
                }
            }
        }
        stride*=n;
    }
    for(int i=0;i<total;i++)dst[i]=data[i].real();
}
extern "C" __attribute__((visibility("default")))
void odds(int n,const int *dim,int mask,void *p,double *dst) {
    switch(n) {
#define SLOT(N) case N:run<N>(dim,mask,p,dst);break
        SLOT(1); SLOT(2); SLOT(3); SLOT(4); SLOT(5); SLOT(6); SLOT(7); SLOT(8); SLOT(9); SLOT(10); SLOT(11); SLOT(12);
        default:std::abort();
    }
}
