// Invariant C moment. This calculation avoids quadrature in the measured
// angle and does not use the six angular sectors from image4().
#define V20FOUR_LIBRARY
#include "v20four.cpp"
using V4=std::array<int,4>;
using M4=std::array<V4,4>;
struct Chart4{
    M4 mat; bool pole[4]; int power[7][4],shift;
};
constexpr int first[6]={0,0,0,1,1,2},second[6]={1,2,3,2,3,3};
constexpr int pair4[6]={0,1,2,2,1,0};
bool legacy26=false;
Chart4 make4(int small,int chart){
    // a,b,c are consecutive ratios of the four sorted projective scales.
    M4 mat{};
    for(int i=0;i<4;i++)mat[i][i]=1;
    auto times=[&](int i,int j){for(int k=0;k<4;k++)mat[i][k]+=mat[j][k];};
    if(small==0&&chart==0){
        times(1,3);                                     // b <= q
    }else if(small==0&&legacy26){
        // Earlier integration mesh for comparison only. The 32-chart
        // version also splits q against b*c in the 124 propagator.
        if(chart==1)times(0,3),times(3,1);
        if(chart==2)times(3,0),times(3,1);
    }else{
        if(small==0)chart--;                           // sort q/b against a and c
        if(chart==0)times(0,3),times(2,3);              // a,c <= q
        if(chart==1)times(3,2),times(0,3);              // a <= q <= c
        if(chart==2)times(3,0),times(2,3);              // c <= q <= a
        if(chart==3)times(0,2),times(3,0);              // q <= a <= c
        if(chart==4)times(2,0),times(3,2);              // q <= c <= a
        if(small==0)times(3,1);
    }
    Chart4 R{};
    R.mat=mat;R.shift=2;
    for(int k=0;k<4;k++){
        int a=mat[0][k],b=mat[1][k],c=mat[2][k],d=mat[3][k];
        int r[]={0,a,a+b,a+b+c};
        int s=a+(small==0?std::min(d,b):0);
        int e[6],legs[4]={};
        for(int j=0;j<6;j++){
            e[j]=r[first[j]]+r[second[j]]+(pair4[j]==small?d:0)-s;
            if(!e[j])legs[first[j]]++,legs[second[j]]++;
        }
        // C is nonzero exactly for a soft leg or a single zero edge.
        int count=std::count(e,e+6,0);
        R.pole[k]=count==5||(count==3&&std::count(legs,legs+4,0)==1);
        R.shift-=R.pole[k];
        int M=2*(r[1]+r[2]+r[3]+d)-4*s;
        for(int j=0;j<7;j++){
            R.power[j][k]=M+(j<6?e[j]:0);
            if(R.power[j][k]>mxrate||R.power[j][k]<1)throw std::runtime_error("power");
        }
    }
    if(R.shift<0)throw std::runtime_error("pole count");
    return R;
}
void moment4(int small,int chart,const std::vector<Node4>&N,Sum&total,long double&vol){
    const int n=N.size()-1;
    auto C=make4(small,chart);
    auto &pole=C.pole;
    for(int i=0;i<n+pole[0];i++)
    for(int j=0;j<n+pole[1];j++)
    for(int k=0;k<n+pole[2];k++)
    for(int l=0;l<n+pole[3];l++){
        const Node4* t[]={&N[i],&N[j],&N[k],&N[l]};
        bool inside=i<n&&j<n&&k<n&&l<n;
        T scale[4]={1,1,1,1},det=1;
        for(int u=0;u<4;u++){
            for(int v=0;v<4;v++)if(C.mat[u][v])scale[u]*=t[v]->x;
            det*=t[u]->jac/(pole[u]?1:t[u]->x);
        }
        T a=scale[0],b=scale[1],c=scale[2],q=scale[3];
        T r[]={1,a,a*b,a*b*c};
        T P=r[1]*r[2]*r[3],L=pi-std::acos(q/2);
        T logs[7]={};
        S W[7]{};
        for(int h=0;h<7;h++){
            W[h][0]=1;
            for(int u=0;u<4;u++){
                int rate=C.power[h][u];
                logs[h]+=rate*t[u]->logt;
                W[h]=mul(W[h],pole[u]?t[u]->pole[rate]:t[u]->reg[rate]);
            }
        }
        for(int m=0;m<n;m++){
            const Node4& az=N[m];
            T st=std::sin(L*az.x),ct=-std::cos(L*az.x);
            T rho=std::sqrt(1+q*q-2*q*ct);
            T wt=8*L*sq(P*q)*det*az.jac/pi;
            for(int flip=0;flip<2;flip++){
                int large=(small+1+flip)%3;
                T s[3]={1,1,1},e[7]={},M=0,E[4]={};
                s[small]=q;s[large]=rho;
                for(int h=0;h<6;h++){
                    e[h]=r[first[h]]*r[second[h]]*s[pair4[h]];
                    M+=e[h];E[first[h]]+=e[h];E[second[h]]+=e[h];
                }
                auto diff=[&](int h,int k){
                    T f;
                    if(h==large&&k!=small)f=q*(q-2*ct);
                    else if(k==large&&h!=small)f=-q*(q-2*ct);
                    else f=sq(s[h])-sq(s[k]);
                    return f*P/(M*M);
                };
                T Z[]={diff(1,2),diff(0,2),diff(0,1)};
                T obs=0;
                for(int h=0;h<6;h++){
                    T y=e[h]*M/(E[first[h]]*E[second[h]]);
                    obs+=3*(e[h]/M)*(1-y);e[h]/=M;
                }
                e[6]=1;
                T lnarg=2*std::log(2*P*q*st/(M*M))-2*az.logt-1;
                T w=wt/sq(M*M);
                if(inside)vol+=w*6*az.reg[0][0]*W[6][2-C.shift];
                w*=obs;
                Result4 accum[7]{};
                kernel(e,Z,accum,inside);
                for(int h=0;h<7;h++){
                    auto U=mul(mul(W[h],az.reg[2]),norm4(lnarg+std::log(e[h])-logs[h]));
                    for(int ch=h==6?6:0;ch<(h==6?10:6);ch++){
                        const S&v=accum[h][ch];
                        for(int ord=0;ord<5-C.shift;ord++){
                            T ans=0;
                            for(int d=0;d<=ord;d++)ans+=((d&1)?-1:1)*v[d]*U[ord-d];
                            total[ch][ord+C.shift]+=(long double)w*ans;
                        }
                    }
                }
            }
        }
    }
}
int main(int argc,char**argv){
    if(argc<2)return 2;
    int n=std::atoi(argv[1]),mapping=argc>2?std::atoi(argv[2]):1;
    if(argc>3)tiny=std::strtod(argv[3],nullptr);
    if(argc>4)legacy26=std::atoi(argv[4])==26;
    if(!(n>1&&tiny>0&&tiny<1&&mapping>0&&mapping<=3))return 2;
    Sum total{};long double vol=0;
    auto nodes=grid4(n,mapping);
    for(int s=0;s<3;s++)for(int c=0;c<(s==0?(legacy26?3:6):5);c++)moment4(s,c,nodes,total,vol);
    std::cout<<std::setprecision(18)<<vol<<'\n';
    for(auto &q:total){
        for(auto x:q)std::cout<<std::setprecision(18)<<x<<' ';
        std::cout<<'\n';
    }
}
