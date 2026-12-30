// Integration of the measured coefficient over the same bins as EERAD3
#define BUBBLES_LIB
#include "bubbles.cpp"
#include <array>
#include <iostream>
#include <iomanip>
int main(int argc,char**argv){
    const int n=argc>1?atoi(argv[1]):22;
    const int q=argc>2?atoi(argv[2]):6;
    auto nodes=gl(q);
    std::array<std::array<R,5>,50> tab={};
    #pragma omp parallel for schedule(dynamic)
    for(int i=0;i<50;i++){
        for(auto [x,w]:nodes) {
            if(i==0||i==49){
                w*=5*powl(x,4); x=powl(x,5);
                if(i==49)x=1-x;
            }
            R z=(i+x)/50;
            auto [p,m,s]=calc(z,n);
            R y=w*2*z*(1-z)*(p.C()+m.C()+s.C());
            for(auto &h:tab[i]){h+=y;y*=z;}
        }
    }
    std::array<R,5> total={};
    std::cout<<std::setprecision(15)<<"z_lo,z_hi,z_mid,Cff_avg\n";
    for(int i=0;i<50;i++){
        std::cout<<i/50.L<<","<<(i+1)/50.L<<","<<(i+.5L)/50<<","<<tab[i][0]<<"\n";
        for(int j=0;j<5;j++) total[j]+=tab[i][j]/50;
    }
    for(auto t:total) std::cerr<<std::setprecision(16)<<t<<"\n";
}
