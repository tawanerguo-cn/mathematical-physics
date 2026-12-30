// Independent reparameterization of the original five-leg projector.
// Only its both-omitted row needs three evaluations of its emission energy.
#include "v20np5_reference.hpp"
#ifdef _WIN32
#define API extern "C" __declspec(dllexport)
#else
#define API extern "C"
#endif
using namespace v20ap;
struct Weight{
    int selector,l;
    T operator()(const Args&a)const{return a.selector==selector&&a.l==l?1:0;}
};
API void np5_ref(double*en,double t,double c,double x,int l,double*out){
    for(int p:{0,1,3}){
        Vec ans{};
        for(int swap=0;swap<2;swap++)for(int k=0;k<3;k++){
            T a=swap?1-T(x):T(x),b=1-a;
            T v=k==0?1:k==1?a:b;
            En E{en[0],en[1],en[2],en[3],en[p]*b/v};
            E[p]*=a/v;
            subrow=k;
            auto q=core(p,E,t,c,Weight{l==p?3:k,l});
            for(int i=0;i<6;i++)ans[i]+=q[i]*(p==1?1:T(.5))/(a*b);
        }
        for(int i=0;i<6;i++)*out++=ans[i];
    }
}
