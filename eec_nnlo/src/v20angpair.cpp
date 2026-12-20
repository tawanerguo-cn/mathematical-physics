#include "v20angpair.hpp"
#ifdef _WIN32
#define API extern "C" __declspec(dllexport)
#else
#define API extern "C"
#endif
using namespace v20ap;
API void single(int p,double*energy,double t,double c,double*out){
    En e;for(int j=0;j<5;j++)e[j]=energy[j];
    Vec q=ap4(p,e,t,c,-1);
    for(auto v:q)*out++=v;
}
