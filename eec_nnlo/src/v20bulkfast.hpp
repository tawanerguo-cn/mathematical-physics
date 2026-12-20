// Uses only the b^0 columns of exact.h. The full 18-column path remains
// available as an independent long-double check. One worker per DLL.
namespace fast0 {
using namespace rr;
using std::array;
struct Compact {
    static constexpr int N5=sizeof(pair5)/sizeof(*pair5),N4=sizeof(mixidx)/sizeof(*mixidx);
    int n5=0,n4=0,k5[N5],k4[N4];
    static constexpr int C4=sizeof(code4)/sizeof(*code4);
    int nc=0,ce[C4],map[C4]{};
    Compact(){
        for(int i=0;i<N5;i++){
            bool use=false;
            for(int j=0;j<5;j++)use|=(wt5[i][3*j]!=0);
            if(use)k5[n5++]=i;
        }
        for(int i=0;i<N4;i++){
            auto&u=mixidx[i];
            if(u[1]%3==0 && u[1]<18){k4[n4++]=i;map[u[0]]=1;}
        }
        for(int i=0;i<C4;i++)if(map[i])ce[nc++]=i;
    }
};
static const Compact tab;
#pragma GCC push_options
#pragma GCC optimize("Ofast")
static void five0(const M&s,Row&out){
    double u[32]={};for(int a=0;a<31;a++)for(int i=0;i<5;i++)if(a>>i&1)
        for(int j=0;j<i;j++)if(a>>j&1)u[a]+=s[i][j];
    u[31]=1;
    constexpr int L=sizeof(mon5)/sizeof(*mon5),D=sizeof(den5[0])/sizeof(*den5[0]);
    alignas(64) static double num[L][120],den[D][120];
    alignas(64) double A[11][120];
    for(int l=0;l<120;l++){
        for(int i=0;i<10;i++)A[i][l]=u[perm5[l][i]];
        A[10][l]=1;
    }
    for(int j=0;j<L;j++){
        auto&m=mon5[j];for(int l=0;l<120;l++)num[j][l]=(A[m[0]][l]*A[m[1]][l])*(A[m[2]][l]*A[m[3]][l]);
    }
    for(int l=0;l<120;l++)for(int j=0;j<D;j++){
        auto&m=den5[l][j];den[j][l]=1/((u[m[0]]*u[m[1]])*(u[m[2]]*u[m[3]])*(u[m[4]]*u[m[5]]));
    }
    for(int i=0;i<tab.n5;i++){
        int k=tab.k5[i];
        auto&a=num[pair5[k][0]];auto&d=den[pair5[k][1]];double v=0;
        for(int l=0;l<120;l++)v+=a[l]*d[l];
        for(int j=0;j<5;j++)out[3*j]+=R(v)*wt5[k][3*j];
    }
    for(int j=0;j<5;j++)out[3*j]/=120;
}
static void four0(const M&s,int l,Row&o){
    int I[4],n=0;for(int i=0;i<5;i++)if(i!=l)I[n++]=i;
    double X[6],B[6];n=0;
    for(int a=0;a<4;a++)for(int b=a+1;b<4;b++){
        int i=I[a],j=I[b];X[n]=s[i][j];B[n++]=rr::E(s,i,j,l);
    }
    for(auto&p:order4){
        double x[7],d[16]={},v[21]={};x[6]=d[0]=1;n=0;
        for(int i=0;i<4;i++)for(int j=i+1;j<4;j++){
            x[n]=X[p[n]];int pair=(1<<i)|(1<<j);
            for(int a=1;a<16;a++)if((a&pair)==pair)d[a]+=x[n];
            n++;
        }
        double t4[Compact::C4];
        for(int i=0;i<tab.nc;i++){
            int k=tab.ce[i];auto&a=code4[k];
            t4[k]=x[a[4]]*x[a[5]]*x[a[6]]/(d[a[0]]*d[a[1]]*d[a[2]]*d[a[3]]);
        }
        for(int i=0;i<tab.n4;i++){
            int j=tab.k4[i];v[mixidx[j][1]]+=mixval[j]*t4[mixidx[j][0]];
        }
        for(int c=0;c<5;c++){
            double a=0;
            for(int k=0;k<6;k++)for(int j=0;j<6;j++)if(mix4[k][c][j])a+=B[p[k]]*mix4[k][c][j]*v[3*j];
            o[3*c]-=a/120;
        }
    }
}
#pragma GCC pop_options
constexpr int powers[4]={1,4,16,64};
constexpr R coeff(int n){
    R a=1;
    for(int k=1;k<=n;k++)a*=R(2*k+1)/(2*k);
    return a;
}
constexpr R factor[4]={coeff(1),coeff(4),coeff(16),coeff(64)};
inline R weight(R z,int k){
    R p=4*z*(1-z);
    for(int i=0;i<k;i++)p=p*p*p*p;
    return factor[k]*p;
}
template<class Mat> static R measure(const Mat&s,int mask,R H,int k){
    R X[5]={},w=0;
    for(int i=0;i<int(s.size());i++)for(int j=0;j<i;j++)if(mask>>i&mask>>j&1)
        X[i]+=s[i][j],X[j]+=s[i][j];
    for(int i=0;i<int(s.size());i++)for(int j=0;j<i;j++)if(mask>>i&mask>>j&1)
        w+=X[i]*X[j]*weight(s[i][j]*H/(X[i]*X[j]),k)/(2*H*H);
    return w;
}
static void forest(const M&s,Row*out,int nk,int ext){
    rrq::M z{};
    if(ext==2)for(int i=0;i<5;i++)for(int j=0;j<5;j++)z[i][j]=s[i][j];
    for(int mask=1;mask<=31;mask++)if(__builtin_popcount(mask)>=3){
        R H=0;
        for(int i=0;i<5;i++)for(int j=0;j<i;j++)if(mask>>i&mask>>j&1)
            H+=s[i][j];
        Row y{};
        if(ext==2){
            rrq::Row t{};
            rrq::jet(z,mask,H,t,1);
            for(int k=0;k<5;k++)y[3*k]=t[3*k];
        }
        else if(ext)jet(s,mask,H,y,1);
        else if(mask==31)five0(s,y);
        else if(__builtin_popcount(mask)==4)four0(s,__builtin_ctz(31-mask),y);
        else jet(s,mask,H,y,0);
        for(int k=0;k<nk;k++){
            R w=measure(s,mask,H,k)/(H*H*H);
            for(int i=0;i<5;i++)out[k][3*i]+=y[3*i]*w;
        }
    }
}
}
