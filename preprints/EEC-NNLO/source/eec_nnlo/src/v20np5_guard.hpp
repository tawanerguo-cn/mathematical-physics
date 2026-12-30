// Integer orbit weights and selective promotion of positive monomial sums.
// Coordinates, outer subtraction and final conversion remain long double.
#include <limits>
namespace np5guard {
using Q=__float128;
constexpr int nk=sizeof(rr::pair5)/sizeof(*rr::pair5);
constexpr int nd=sizeof(rr::den5[0])/sizeof(*rr::den5[0]);
constexpr int nm=sizeof(rr::mon5)/sizeof(*rr::mon5);
struct Index{
    int n=0,id[nk],w[nk][5],peak[nk];
    Index(){
        for(int k=0;k<nk;k++){
            int high=0;
            for(int c=0;c<5;c++){
                w[n][c]=int(std::llround(rr::wt5[k][3*c]*48));
                high=std::max(high,std::abs(w[n][c]));
            }
            if(high){peak[n]=high;id[n++]=k;}
        }
    }
};
static const Index tab;
static R tol=1.e-8L;
struct Report{R count,terms,promoted,est,peak,soft;};
static Report info;
template<class T>
void masses(T*u,const rr::M&S){
    for(int a=0;a<31;a++)for(int i=0;i<5;i++)if(a>>i&1)
        for(int j=0;j<i;j++)if(a>>j&1)u[a]+=T(S[i][j]);
    u[31]=1;
}
inline Q mono(const Q*u,int l,int k){
    const auto& m=rr::mon5[rr::pair5[k][0]];
    const auto& d=rr::den5[l][rr::pair5[k][1]];
    auto at=[&](int i){return m[i]==10?Q(1):u[rr::perm5[l][m[i]]];};
    return ((at(0)*at(1))*(at(2)*at(3)))/
        ((u[d[0]]*u[d[1]])*(u[d[2]]*u[d[3]])*(u[d[4]]*u[d[5]]));
}
V five(const rr::M&S,R chart,bool all){
    using namespace rr;
    static double num[nm][120],den[nd][120];
    double u[32]={};masses(u,S);
    for(int l=0;l<120;l++){
        double a[11];for(int i=0;i<10;i++)a[i]=u[perm5[l][i]];a[10]=1;
        for(int k=0;k<nm;k++){auto&m=mon5[k];num[k][l]=(a[m[0]]*a[m[1]])*(a[m[2]]*a[m[3]]);}
        for(int k=0;k<nd;k++){auto&d=den5[l][k];den[k][l]=1/((u[d[0]]*u[d[1]])*(u[d[2]]*u[d[3]])*(u[d[4]]*u[d[5]]));}
    }
    double values[nk];long double size=0;
    for(int i=0;i<tab.n;i++){
        int k=tab.id[i];
        auto&a=num[pair5[k][0]];auto&d=den[pair5[k][1]];
        double v=0;
        for(int l=0;l<120;l++)v+=a[l]*d[l];
        values[i]=v;
        size+=v*tab.peak[i];
    }
    const long double scale=chart/(120*48);
    // 120 positive products, <=6 positive terms per subset mass, then one
    // signed accumulation per color in extended precision.
    long double rel=200*std::numeric_limits<double>::epsilon()
                    +(nk+10)*std::numeric_limits<long double>::epsilon();
    bool retry=all||!std::isfinite(size)||size*std::abs(scale)*rel>tol;
    Q q[32]={},sumq[5]={};
    if(retry)masses(q,S);
    V out{};long double estimate=0;
    for(int i=0;i<tab.n;i++){
        long double e=values[i]*tab.peak[i]*std::abs(scale)*rel;
        if(retry&&(all||!std::isfinite(e)||e>tol/tab.n)){
            Q a=0;
            for(int l=0;l<120;l++)a+=mono(q,l,tab.id[i]);
            for(int j=0;j<5;j++)if(tab.w[i][j])sumq[j]+=a*tab.w[i][j];
            estimate+=static_cast<long double>(a)*tab.peak[i]*std::abs(scale)*4.e-30L;
            info.promoted++;
        }else{
            for(int j=0;j<5;j++)if(tab.w[i][j])out[j]+=static_cast<long double>(values[i])*tab.w[i][j];
            estimate+=e;
        }
    }
    for(int i=0;i<5;i++)out[i]=static_cast<long double>((sumq[i]+out[i])*scale);
    info.count++;info.terms+=tab.n;info.est+=estimate;
    info.peak=std::max(info.peak,estimate);
    return out;
}
V guarded(int j,const E&e,R t,R u,R c,R d,R cd,int ext){
    if(!t||!u)return unit(j,e,t,u,c,d,cd,1);
    if(chosen!=31){
        bool high=ext==4||std::min({t,u,t*u})<1.e-8L;
        if(high)info.soft++;
        return unit(j,e,t,u,c,d,cd,high?2:1);
    }
    rr::M s{};
    R w=rr::chart(j,e.data(),t,u,c,d,cd,s);
    if(!w)return {};
    R H=0;
    for(int i=0;i<5;i++)for(int k=0;k<i;k++)H+=s[i][k];
    R a=w*t*u*(j?t:1)*sq(e[0]*e[1]*e[2]*e[3]*e[4])*measured/(H*H*H);
    return five(s,a,ext==4);
}
}
API void np5_info(double*out){
    const auto&t=np5guard::info;
    for(R a:{t.count,t.terms,t.promoted,t.est,t.peak,t.soft})*out++=double(a);
}
