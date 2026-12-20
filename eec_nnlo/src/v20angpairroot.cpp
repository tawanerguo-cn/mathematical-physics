#include "v20angpair.hpp"
#ifdef _WIN32
#define API extern "C" __declspec(dllexport)
#else
#define API extern "C"
#endif
using namespace v20ap;
struct Fix {
    int sel,l;
    T wt;
    T operator()(const Args& a)const{return a.selector==sel&&a.l==l?wt:0;}
};
static Vec projected(int p,int sel,int l,int i,int j,En e,T c,T t,T z,T*root=nullptr) {
    const T h=1+t-2*std::sqrt(t)*c;
    Inv D={{{0,1,1,t},{1,0,1,h},{1,1,0,1},{t,h,1,0}}};
    auto at=[&](int a,int b){return D[a==4?p:a][b==4?p:b];};
    auto use=[&](int a){
        if(a==p)return sel<=1;
        if(a==4)return sel==0||sel==2;
        return l!=a;
    };
    T g=at(i,j);
    if(!g||!use(i)||!use(j))return {};
    T Y=0,Z=0,H=0;
    for(int k=0;k<5;k++)if(k!=i&&use(k)){
        Y+=at(i,k)*e[k];
        Z+=at(j,k)*e[k];
        for(int m=0;m<k;m++)if(m!=i&&use(m))H+=at(m,k)*e[m]*e[k];
    }
    T a=(z*Y*Z-g*H)/((1-z)*Y*g);
    if(a<=0)return {};
    if(root)*root=a;
    e[i]=a;
    return core(p,e,t,c,Fix{sel,l,e[j]*g/(2*(1-z)*z*z*Y)});
}
static Vec density(int p,En e,T c,T t,T z,int orientation){
    Vec out{};
    for(int sel=0;sel<4;sel++)
    for(int l=-1;l<4;l++){
        if((sel==3)!=(l==p))continue;
        for(int i=0;i<5;i++)for(int j=0;j<i;j++){
            En E=e;
            if(orientation)E[4]=e[i]; // e0=1, e_i solved
            else E[0]=e[j];            // e4=1, e_j solved
            auto x=projected(p,sel,l,orientation?i:j,orientation?j:i,E,c,t,z);
            for(int k=0;k<10;k++)out[k]+=x[k];
        }
    }
    return out;
}
API void angle(int n,int p,double*input,double target,int orientation,double*out){
    for(int i=0;i<n;i++){
        En e;for(auto&u:e)u=*input++;
        T t=*input++,c=*input++;
        Vec x=density(p,e,c,t,target,orientation);
        for(auto v:x)*out++=v;
    }
}
API void checkroot(int n,int p,int sel,int l,int i,int j,double*input,double*out){
    for(int k=0;k<n;k++){
        En e;for(auto&u:e)u=*input++;
        T t=*input++,c=*input++,z=*input++,root=0;
        auto q=projected(p,sel,l,i,j,e,c,t,z,&root);
        *out++=root;
        for(auto v:q)*out++=v;
    }
}

