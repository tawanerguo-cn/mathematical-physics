// Monomial sector Mellin cubature for v8six.py
#include <cstdio>
#include <cmath>
#include <cstdlib>
#include <algorithm>
#include <vector>
using namespace std;
#ifdef FAST
using R=double;
#else
using R=long double;
#endif
void rd(R &x) { long double t; if(scanf("%Lf",&t)!=1) std::abort(); x=t; }
constexpr int L=9;
struct Poly {R c[L]{};};
inline Poly mul(const Poly&a,const Poly&b,int n) {
    Poly r;
    for(int i=0;i<=n;i++) for(int j=0;j<=n-i;j++) r.c[i+j]+=a.c[i]*b.c[j];
    return r;
}
inline R power(R x,int n) {
    if(n<0) return 1/power(x,-n);
    R y=1;
    for(;n;n>>=1,x*=x)if(n&1)y*=x;
    return y;
}
int N,dim,mask,n1,n2,tn,depth,mnp,mode,Nh;
Poly hyper[30000],sinc;
struct Row {int p[8];Poly amp;};
struct Node {R f[7],pre,lg; Poly w;};
R z,ep;
Row rows[1000];
Node nodes[6][128];
struct Pair {R a,b;};
Poly run(int i,const R*t,R pre,R lg,const Poly&w) {
    Poly res;
    if(i!=dim) {
        for(int j=0;j<N;j++) {
            auto &n=nodes[i][j]; R x[7];
            for(int l=0;l<7;l++) x[l]=t[l]*n.f[l];
            Poly ret=run(i+1,x,pre*n.pre,lg+n.lg,mul(w,n.w,depth));
            for(int k=0;k<=depth;k++)res.c[k]+=ret.c[k];
        }
        return res;
    }
    R X=t[0],P=t[1],Q=t[2],p=t[3],q=t[4],r=t[5],s=t[6];
    R k=1-z, ell=X+P+Q,Z0=k*(X+P)+Q,R0=k*X+P+Q;
    R xy=X*Q/(ell*Z0),m=k*P/Z0,A=k*X/Z0,B=Q*R0/(ell*Z0),R12=z*xy,Z=z*P/R0,W=Z0/R0;
    R U=k*(X+P)/Z0,V=(P+Q)/ell;
    R C=1+r*U/A+s*V/B;
    R D=1+p+q+r+s+p*r+q*s+Z*(p*q+r*s)+W*(p*s+q*r);
    R Dp=1+r+Z*q+W*s,Dq=1+s+Z*p+W*r;
    pre*=k*xy*xy*m*C/(ell*Z0*Z0*power(U,n1)*power(V,n2)*D);
    lg+=log(D*C/(xy*xy*m*m));
    if(mode==1||mode==2)pre*=-D/(mode==1?Dp:Dq);
    if(mode==3){
        pre*=D/Z;
        lg+=log(W*(1+r+s)*(1+r+s)/(Z*D));
    }
    if(mode==4)pre*=D*D/(Dp*Dq);
    R basis[8]={A,B,R12,m,1/C,Dp/D,Dq/D,Z/D};
    R vv[8][10];
    for(int l=0;l<8;l++){
        R f=basis[l],inv=1/f;
        vv[l][3]=1;
        vv[l][2]=inv;vv[l][1]=inv*inv;vv[l][0]=inv*inv*inv;
        for(int j=4;j<=7;j++) vv[l][j]=vv[l][j-1]*f;
    }
    Poly a;
    for(int j=0;j<tn;j++) {
        auto&row=rows[j]; R f=1;
        for(int l=0;l<8;l++)f*=vv[l][3+row.p[l]];
        if((mode==1&&row.p[6])||(mode==2&&row.p[5])){
            R x=Z*D/(Dp*Dq),acc=0;
            for(int n=0;n<=depth;n++) {
                R y=row.amp.c[n];
                a.c[n]+=f*(x*y+(x-1)*acc);acc+=y;
            }
        }else for(int n=0;n<=depth;n++)a.c[n]+=f*row.amp.c[n];
    }
    Poly e;e.c[0]=ep==0?pre:pre*exp(ep*lg);
    for(int j=1;j<=depth;j++)e.c[j]=e.c[j-1]*lg/j;
    if(mode==3) e=mul(e,sinc,depth);
    if(mode==4) {
        R x=Z*D/(Dp*Dq);
        Poly u;
        for(int i=0;i<=depth;i++) {
            R t=0;
            for(int j=Nh;j>=0;j--)t=t*x+hyper[j].c[i];
            u.c[i]=t;
        }
        e=mul(e,u,depth);
    }
    return mul(w,mul(e,a,depth),depth);
}
int main(){
    int nch;
    if(scanf("%d%d",&nch,&N)!=2)return 1; rd(z);rd(ep);
    Nh=(int)ceil(-45/log(z));
    if(Nh>=30000)return 1;
    for(int i=0;i<=Nh;i++)for(int j=0;j<L;j++)hyper[i].c[j]=((i?i*hyper[i-1].c[j]:R(j==0))-(j?hyper[i].c[j-1]:0))/(i+1);
    R pi=acosl(-1.L);
    sinc.c[0]=1;
    for(int i=2;i<L;i+=2){
        R a=1;
        for(int j=2;j<=i;j+=2){a*=-pi*pi/(j*(j+1));sinc.c[i]-=a*sinc.c[i-j];}
    }
    for(int g=0;g<nch;g++) {
        scanf("%d%d%d%d%d%d%d",&dim,&mask,&n1,&n2,&tn,&depth,&mnp);
        mode=mask>>4;mask=mask&15;
        for(int i=0;i<tn;i++){
            for(auto&v:rows[i].p)scanf("%d",&v);
            for(int j=0;j<=depth;j++)rd(rows[i].amp.c[j]);
        }
        for(int i=0;i<dim;i++) {
            int a[7],d,b;
            for(auto&v:a)scanf("%d",&v);
            scanf("%d%d",&b,&d);
            for(int j=0;j<N;j++){
                auto &n=nodes[i][j]; R x;
                rd(x);
                for(int l=0;l<7;l++) n.f[l]=power(x,a[l]);
                int m=-b;
                for(auto v:a)m+=v;
                n.pre=power(x,m);
                n.lg=d*logl(x);
                for(int l=0;l<=depth;l++)rd(n.w.c[l]);
            }
        }
        R t[7]={1,1,1,1,1,1,1};
        for(int i=0;i<4;i++) if(!(mask&(1<<i))) t[3+i]=0;
        Poly w; w.c[0]=1;
        auto ans=run(0,t,1,0,w);
        printf("%d",depth);
        for(int k=0;k<=depth;k++)printf(" %.22Le",(long double)ans.c[k]);
        puts("");
    }
}
