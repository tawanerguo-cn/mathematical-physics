// Instantiate the production code with exact rational spinors and phases.
#define main purespin_exact_main
#include "v20purespin_exact.cpp"
#undef main
namespace checkspin {
inline bool operator>(const Q& a,const Q& b){return mpq_cmp(a.t,b.t)>0;}
}
#include "v20mixspin.hpp"
template<class T> T call(const T* x,bool supplied){
    if(supplied)return mixspin::tree(x[0],x[1],x+2,x+5,x+8,x+11,x[14],x[15]);
    return mixspin::tree(x[0],x[1],x+2,x+5,x+8,x+11);
}
int main(){
    using checkspin::Q;
    std::string str;
    while(std::cin>>str){
        Q x[16];long double w[16];double d[16];
        for(int j=0;j<16;j++){
            if(j && !(std::cin>>str))return 2;
            if(mpq_set_str(x[j].t,str.c_str(),10))return 3;
            mpq_canonicalize(x[j].t);
            w[j]=x[j].number();d[j]=double(w[j]);
        }
        Q ans=call(x,true);
        assert(mpq_cmp(ans.t,call(x,false).t)==0);
        std::cout<<ans.text()<<' '<<std::setprecision(24)<<call(w,true)<<' '<<call(d,true)<<' '
            <<call(w,false)<<' '<<call(d,false)<<'\n';
    }
}
