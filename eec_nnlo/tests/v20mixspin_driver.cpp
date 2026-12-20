#include "v20mixspin.hpp"
#include <cstdio>
int main(){
    long double x[14]={.8,.7,.3,.6,.5,.1,.2,.7,1.,0.,-1.,0.,1.,0.};
    for(int i=0;i<3;i++){
        const auto u=mixspin::tree(x[0],x[1],x+2,x+5,x+8,x+11);
        std::printf("%.20Lg\n",u);x[2]+=.13L;
    }
}
