#include "v20angpair.hpp"
#ifdef _WIN32
#define API extern "C" __declspec(dllexport)
#else
#define API extern "C"
#endif
using namespace v20ap;
struct Window{
    T target,power;
    T operator()(const Args& a) const{
        if(target<0)return Cweight(a);
        T X[4]={},w=0;
        for(int i=0;i<4;i++)for(int j=0;j<4;j++)if(j!=a.l)X[i]+=a.S[i][j];
        for(int i=0;i<4;i++)if(i!=a.l)for(int j=0;j<i;j++)if(j!=a.l){
            T s=a.S[i][j],z=s*a.H/(X[i]*X[j]);
            if(z<=0||z>=1)continue;
            w+=X[i]*X[j]*std::exp(power*(target*std::log(z/target)+(1-target)*std::log((1-z)/(1-target))))/(2*a.H*a.H);
        }
        return w;
    }
};
API void fast(int n,int p,double*input,double target,double power,double*out){
    for(int i=0;i<n;i++){
        En e;for(auto&u:e)u=*input++;
        T t=*input++,c=*input++;
        Vec x=core(p,e,t,c,Window{target,power});
        for(auto v:x)*out++=v;
    }
}
