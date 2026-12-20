// Connected one-scale bubbles and triangles. No infrared subtraction added.
#include <algorithm>
#include <array>
#include <iomanip>
#include <iostream>
#include <cmath>
#include <chrono>
#include "v4b_geom.hpp"
#include "geometry.hpp"
using Jet=std::array<T,5>;
using BulkResult=std::array<Jet,6>;
#if defined(__AVX512F__) && !defined(BULKSCALAR)
const int LANES=8;
#elif defined(__AVX2__) && !defined(BULKSCALAR)
const int LANES=4;
#else
const int LANES=1;
#endif
typedef double Wide __attribute__((vector_size(8*LANES)));
#ifdef BULKTRI
struct WideResult{Wide x[18][5]{};Wide *operator[](int i){return x[i];}};
#include "tri.hpp"
#include "v20vvbulk_tri.hpp"
const int small_orbits=12;
#else
const int small_orbits=6;
struct WideResult{Wide x[6][5]{};Wide *operator[](int i){return x[i];}};
#include "rv.hpp"
struct Batch {
    int side=0,n=0;
    Wide e[10]{},w[5]{};
    WideResult totals{};
    void apply(){
        if(!n)return;
        for(int i=n;i<LANES;i++){
            for(int j=0;j<10;j++)e[j][i]=1;
            for(int j=0;j<5;j++)w[j][i]=0;
        }
        WideResult v{};
        if(side)kernel3(e,v);else kernel2(e,v);
        for(int i=0;i<6;i++)for(int j=0;j<5;j++)for(int k=0;k<=j;k++)totals[i][j]+=v[i][k]*w[j-k];
        n=0;
    }
    void add(const T*values,const Jet&weights){
        for(int j=0;j<10;j++)e[j][n]=values[j];
        for(int j=0;j<5;j++)w[j][n]=weights[j];
        if(++n==LANES)apply();
    }
    void finish(BulkResult&result){
        apply();
        for(int i=0;i<6;i++)for(int j=0;j<5;j++)for(int k=0;k<LANES;k++)result[i][j]+=totals[i][j][k];
    }
};
#endif
Jet mult(const Jet&a,const Jet&b){
    Jet r{};for(int j=0;j<5;++j)for(int k=0;k<5-j;++k)r[j+k]+=a[j]*b[k];return r;
}
Jet plus(Jet a,const Jet&b){for(int i=0;i<5;++i)a[i]+=b[i];return a;}
Jet scale(Jet a,T b){for(auto&v:a)v*=b; return a;}
Jet shift(Jet a,int n){for(int j=4;j>=0;j--)a[j]=j<n?0:a[j-n];return a;}
// b^[d>0] int x^(-d+rate*b) L_k(x) dx, first computed for rate=1.
Jet moment(int k,int d){
    Jet p{1},q{1},v{};int order=(d>0);
    for(int j=0;j<k;j++)p=mult(p,{T(-d-j),1});
    for(int j=1;j<=k+1;j++){
        if(j==d)order--;
        else q=mult(q,{T(j-d),1});
    }
    p=shift(p,order);
    for(int j=0;j<5;j++){
        T a=p[j];for(int h=1;h<=j;h++)a-=q[h]*v[j-h];v[j]=a/q[0];
    }
    return v;
}
struct BulkNode{
    T s,x,dx,ls;
    Jet J[4][16];
};
T face=1.e-11;
std::vector<BulkNode> gridbulk(int n,int mapping,bool pin=false){
    std::vector<BulkNode> grid;
    for(auto t:gauss(n)){
        BulkNode h{};
        h.s=t.x; h.ls=logl(t.x);
        T r=1;for(int j=1;j<mapping;j++)r=1+r*t.y;
        h.x=t.x*r; h.dx=mapping*powl(t.y,mapping-1);
        for(int d:{0,1,3}){
            Jet base{};T pk=1,prev=0;
            for(int k=0;k<n;k++){
                base=plus(base,scale(moment(k,d),pk*(2*k+1)*t.w));
                T next=((2*k+1)*(2*t.x-1)*pk-k*prev)/(k+1);prev=pk;pk=next;
            }
            for(int a=0;a<16;a++){
                if(d&&a==0)continue;
                T scale=(d?1.L/a:1)*powl(t.x,d);
                for(int j=0;j<5;j++){h.J[d][a][j]=scale*base[j];scale*=a;}
            }
        }
        grid.push_back(h);
    }
    if(pin&&face>0){
        BulkNode end{};
        end.s=face;end.ls=logl(face);
        T r=1;for(int j=1;j<mapping;j++)r=1+r*(1-face);
        end.x=face*r;end.dx=mapping*powl(1-face,mapping-1);
        for(int a=1;a<16;a++){
            end.J[1][a][0]=face/a;
            for(auto &h:grid){
                h.J[1][a]=shift(h.J[0][a],1);
                end.J[1][a]=plus(end.J[1][a],scale(h.J[1][a],-face/h.s));
            }
        }
        grid.push_back(end);
    }
    return grid;
}
Jet normbulk(T l){
    constexpr T z2=1.644934066848226436472415166646L,z3=1.202056903159594285399738161511L,z4=1.08232323371113819151600369654L;
    constexpr T c2=.5L-5.5L*z2,c3=5*z3-1.L/3,c4=.25L-59*z4/4;
    return {1,l,c2+l*l/2,c3+c2*l+l*l*l/6,c4+c3*l+c2*c2/2+c2*l*l/2+sq(l*l)/24};
}
void angular(int sector,int chart,const std::vector<BulkNode>&reg,const std::vector<BulkNode>&plain,
             const std::vector<BulkNode>&leg,int part,T split,BulkResult&ans,int only,int orientation){
    bool outer=sector==5;
    int family=outer?4:(sector==4?2:0);
    T ratio=1;
    if(sector==2)ratio=std::min(1.L,sqrtl((eta-t0)/(2*t0)));
    if(sector==3)ratio=std::min(1.L,sqrtl(2*t0/(eta-t0)));
    int ab=(sector==1||sector==3)?0:2;
    const auto& yg=part==1?leg:reg;
    Batch batch[2];batch[1].side=1;
    for(auto& k:reg)
    for(auto& a:plain)
    for(auto& x:reg)
    for(auto& y:yg){
        if((chart!=2||outer)&&x.s==face)continue;
        if(chart!=1&&k.s==face)continue;
        if(part==2&&y.s==face)continue;
        T X=x.x,Y=y.x,t=k.x,r,det,dy=y.dx;
        if(part==1)Y*=split,dy*=split;
        if(part==2)Y=split+(1-split)*Y,dy*=1-split;
        // image4 is a density in dlog X dlog Y. The legacy grid hid
        // the remaining dlog measures inside its pole cardinal weights.
        T measure=(chart?1/Y:1)*((chart==2&&!outer)?1/X:1);
        if(outer){
            if(chart==0)r=Y*Y*t,det=Y/X;
            else r=t*t,Y*=t,det=2*t/X;
        }else if(chart==0)r=sq(X*Y)*t,det=X*Y;
        else if(chart==1)r=sq(X*t),Y*=t,det=2*X*t;
        else r=t*t,X*=t,det=2*t;
        T den=1+(ratio-1)*a.x;
        auto I=image4(sector,X,Y,ratio*a.x/den,r);
        T wt=I.w*det*measure*x.dx*dy*k.dx*a.dx*ratio/sq(den);
        T common=I.lnarg-1-ab*a.ls;
        for(int rev=0;rev<2;rev++){
            T E[]={I.g,I.A*(rev?I.v:I.u),I.A*(rev?I.k:I.h),I.B*(rev?I.u:I.v),I.B*(rev?I.h:I.k),I.m,0,0,0,0};
            E[6]=E[0]+E[1]+E[3]; E[7]=E[0]+E[2]+E[4]; E[8]=E[1]+E[2]+E[5]; E[9]=E[3]+E[4]+E[5];
            for(int side=0;side<2;side++){
                for(int j=0;j<(side?4:small_orbits);j++){
                    T e[10];for(int l=0;l<10;l++)e[l]=E[perms[j+side*small_orbits][l]];
                    if(only>=0&&side!=only)continue;
                    auto q=rr[family][rev][chart][j][side];
                    if((q.dy==3)!=(part!=0)&&split>0)continue;
                    if(part==2)q.ay=q.dy=0;
                    if((x.s==face&&q.dx!=1)||(y.s==face&&q.dy!=1)||(k.s==face&&q.dp!=1))continue;
                    int offset=2-(q.dx>0)-(q.dy>0)-(q.dp>0);
                    Jet W=mult(mult(x.J[q.dx][q.ax],y.J[q.dy][q.ay]),mult(k.J[q.dp][q.ap],a.J[0][ab]));
                    T l=common+logl(e[side?6:0])-q.ax*x.ls-q.ay*y.ls-q.ap*k.ls;
                    W=scale(shift(mult(W,normbulk(l)),offset),wt);
#ifdef BULKTRI
                    if(part==2)q.by=0;
                    Jet WB=mult(mult(x.J[q.dx][q.bx],y.J[q.dy][q.by]),mult(k.J[q.dp][q.bp],a.J[0][ab]));
                    T lb=common+logl(side?1:e[6])-q.bx*x.ls-q.by*y.ls-q.bp*k.ls;
                    WB=scale(shift(mult(WB,normbulk(lb)),offset),wt);
                    batch[side].add(e,W,WB);
#else
                    batch[side].add(e,W);
#endif
                }
            }
        }
    }
    for(auto&v:batch)v.finish(ans);
}
int main(int argc,char**argv){
    if(argc<4)return 2;
    auto start=std::chrono::steady_clock::now();
    setrules();
    z=strtold(argv[1],nullptr);
    t0=sqrtl(z)/(1+sqrtl(1-z));eta=(1+t0)/2;
    int n=atoi(argv[2]),mapping=atoi(argv[3]);
    T split=argc>4?strtold(argv[4],nullptr):.25L;
    int only=argc>5?atoi(argv[5]):-1;
    int special=argc>6?atoi(argv[6]):n;
    if(argc>7)face=strtold(argv[7],nullptr);
    auto grid=gridbulk(n,mapping,true),plain=gridbulk(n,1),leg=gridbulk(special,1);
    BulkResult ans{};
    for(int i=0;i<6;i++)for(int h=0;h<3;h++){
        if(i==5&&h==1)continue;
        angular(i,h,grid,plain,leg,0,split,ans,only,0);
        if(split>0&&h!=0)for(int p:{1,2})angular(i,h,grid,plain,leg,p,split,ans,only,0);
    }
    for(const auto& c:ans){
        for(auto v:c)std::cout<<std::setprecision(18)<<v<<" ";
        std::cout<<"\n";
    }
    std::cerr<<std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()<<" seconds\n";
}
