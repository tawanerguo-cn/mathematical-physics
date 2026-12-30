#include <algorithm>
#include <cmath>
#include <array>
#include "exact.h"
#ifdef _WIN32
#define API extern "C" __declspec(dllexport)
#else
#define API extern "C"
#endif
using namespace std;
using R=long double;
using Row=array<R,18>;
using M=array<array<R,5>,5>;
constexpr R pi=3.14159265358979323846L,cut=0.56145948356688516982L;
template<class T> void five(const M&s,Row&out){
    T u[32]={};for(int a=0;a<31;a++)for(int i=0;i<5;i++)if(a>>i&1)
        for(int j=0;j<i;j++)if(a>>j&1)u[a]+=s[i][j];
    u[31]=1;
    constexpr int L=sizeof(mon5)/sizeof(*mon5),D=sizeof(den5[0])/sizeof(*den5[0]);
    static thread_local T num[L][120],den[D][120];
    for(int l=0;l<120;l++){
        T a[11];for(int i=0;i<10;i++)a[i]=u[perm5[l][i]];a[10]=1;
        for(int j=0;j<L;j++){auto&m=mon5[j];num[j][l]=(a[m[0]]*a[m[1]])*(a[m[2]]*a[m[3]]);}
        for(int j=0;j<D;j++){auto&m=den5[l][j];den[j][l]=1/((u[m[0]]*u[m[1]])*(u[m[2]]*u[m[3]])*(u[m[4]]*u[m[5]]));}
    }
    for(int k=0;k<int(sizeof(pair5)/sizeof(*pair5));k++){
        auto&a=num[pair5[k][0]];auto&d=den[pair5[k][1]];T v=0;
        for(int l=0;l<120;l++)v+=a[l]*d[l];
        for(int j=0;j<18;j++)out[j]+=R(v)*wt5[k][j];
    }
    for(auto&x:out)x/=120;
}
R E(const M&s,int i,int j,int l){
    return s[i][j]/(s[i][l]*s[j][l])*expl(-cut*(s[i][l]+s[j][l])/s[i][j]);
}
void four(const M&s,int l,Row&o){
    int I[4],n=0;for(int i=0;i<5;i++)if(i!=l)I[n++]=i;
    R X[6],B[6];n=0;
    for(int a=0;a<4;a++)for(int b=a+1;b<4;b++){
        int i=I[a],j=I[b];X[n]=s[i][j];B[n++]=E(s,i,j,l);
    }
    for(auto&p:order4){
        R x[7],d[16]={},v[21]={};x[6]=d[0]=1;n=0;
        for(int i=0;i<4;i++)for(int j=i+1;j<4;j++){
            x[n]=X[p[n]];int pair=(1<<i)|(1<<j);
            for(int a=1;a<16;a++)if((a&pair)==pair)d[a]+=x[n];
            n++;
        }
        R t4[sizeof(code4)/sizeof(*code4)];
        for(int k=0;k<int(sizeof(code4)/sizeof(*code4));k++){
            auto&a=code4[k];R y=x[a[4]]*x[a[5]]*x[a[6]]/(d[a[0]]*d[a[1]]*d[a[2]]*d[a[3]]);
            t4[k]=y;
        }
        for(int j=0;j<int(sizeof(mixidx)/sizeof(*mixidx));j++)v[mixidx[j][1]]+=mixval[j]*t4[mixidx[j][0]];
        for(int k=0;k<6;k++)for(int c=0;c<6;c++)for(int j=0;j<7;j++)
            if(mix4[k][c][j])for(int q=0;q<3;q++)o[3*c+q]-=B[p[k]]*mix4[k][c][j]*v[3*j+q]/120;
    }
}
void three(const M&s,int a,int l,R sum,Row&o){
    int I[3],n=0;for(int i=0;i<5;i++)if(i!=a&&i!=l)I[n++]=i;
    for(int k=0;k<3;k++){
        int g=I[k],i=I[(k+1)%3],j=I[(k+2)%3];R u=s[g][i],v=s[g][j];
        R tree[3]={(2*sum*s[i][j]+u*u+v*v)/(u*v),0,(u+v)*(u+v)/(u*v)};
        tree[1]=tree[0]+tree[2];
        R A[2]={},B[2]={},Z[5][2]={};
        for(int m=0;m<3;m++){
            int r=I[(m+1)%3],t=I[(m+2)%3];R d=s[r][t];
            R x=s[r][a],y=s[t][a],p=s[r][l],q=s[t][l],w=s[a][l];
            R ex=expl(-cut*(x+y)/d),ey=expl(-cut*(p+q)/d),eu=d/(x*y),ev=d/(p*q);
            R b=eu*ex,c=ev*ey,X=x/(x+p),Y=y/(y+q);
            R K=d/(w*(x+p)*(y+q)),P=(X-Y)*(X-Y)/(w*w);
            R L=(1-(X+Y-2*X*Y)/2)*(d/w*(1/(x*q)+1/(y*p))-eu*ev)+P-2*K;
            R cor=b*(E(s,r,a,l)+E(s,t,a,l)-c)+c*(E(s,r,l,a)+E(s,t,l,a)-b);
            for(int h=0;h<2;h++){
                R cd=(k==m)?(h?-1:2):h;
                A[h]+=cd*b;B[h]+=cd*c;
                Z[h+1][0]+=cd*(cor-L*ex*ey);
                Z[h+1][1]-=cd*P*ex*ey;
                Z[h+3][0]-=2*cd*(K-P)*ex*ey;
            }
        }
        for(int m=0;m<2;m++)for(int n=0;n<2;n++)Z[m+n][0]+=A[m]*B[n];
        for(int c=0;c<5;c++)for(int j=0;j<3;j++)
            o[3*c+j]+=(tree[j]*Z[c][0]+(j?tree[j-1]*Z[c][1]:0))/60;
    }
}
void jet(const M&s,int mask,R H,Row&v,int ext){
    if(mask==31){if(ext)five<R>(s,v);else five<double>(s,v);return;}
    int a=-1,l=-1;for(int i=0;i<5;i++)if(!(mask>>i&1)){l=a;a=i;}
    if(l<0)four(s,a,v);else three(s,a,l,H,v);
}
void mult(Row&out,const Row&v,R wt,R a,R b){
    for(int i=0;i<18;i+=3){
        out[i]+=wt*v[i];out[i+1]+=wt*(v[i+1]+a*v[i]);
        out[i+2]+=wt*(v[i+2]+a*v[i+1]+(b+a*a/2)*v[i]);
    }
}
void event(const M&s,R target,Row&out,int ext){
    for(int mask=1;mask<=31;mask++){
        if(__builtin_popcount(mask)<3)continue;
        R H=0,X[5]={};
        for(int i=0;i<5;i++)for(int j=0;j<5;j++)if(mask>>j&1){
            X[i]+=s[i][j];if(i<j&&(mask>>i&1))H+=s[i][j];
        }
        R fac=1/(H*H*H),expo=-5*logl(H);
        M D;R W=0;
        for(int i=0;i<5;i++)for(int j=0;j<5;j++){
            D[i][j]=s[i][j]*H/(X[i]*X[j]);
            if(i<j&&(mask>>i&mask>>j&1))W+=3*s[i][j]*(1-D[i][j])/H;
        }
        if(target<0){Row v{};jet(s,mask,H,v,ext);mult(out,v,W*fac,expo,0);continue;}
        for(int a=0;a<5;a++)for(int b=a+1;b<5;b++)if(mask>>a&mask>>b&1){
            R z=target,t=D[a][b],u=(t-.04L)/.92L;
            if(u<=0||u>=1)continue;
            R r=expl(-fabsl(1/(1-u)-1/u)),psi=r/((1+r)*(1+r))*(1/(u*u)+1/((1-u)*(1-u)))/.92L;
            if(!psi)continue;
            R R2=sqrtl(z*(1-t)/(t*(1-z))),A=(1/R2-1)/(4*(1-t)),B=(R2-1)/(4*t);
            R U[5],V[5],d[5],N=0,jac=1;
            for(int i=0;i<5;i++){
                U[i]=2*(1-D[i][a]-D[i][b]);V[i]=2*(D[i][b]-D[i][a]);
                d[i]=sqrtl(1+A*U[i]*U[i]+B*V[i]*V[i]);
                if(mask>>i&1)N+=X[i]*d[i]/(2*H);
                if(i!=a&&i!=b)jac/=d[i];
            }
            M m{};
            for(int i=0;i<5;i++)for(int j=0;j<i;j++){
                R p=U[i]-U[j],q=V[i]-V[j],w=d[i]-d[j];
                m[i][j]=m[j][i]=X[i]*X[j]*(D[i][j]+(A*p*p+B*q*q-w*w)/4)/(H*N*N);
            }
            R wt=psi*t*(1-t)*X[a]*X[b]*d[a]*d[b]*jac/(2*z*(1-z)*N*N*H*H*powl(N,7));
            Row v{};jet(m,mask,H,v,ext);
            mult(out,v,wt*fac,expo-8*logl(N),0);
        }
    }
}
API void checkjet(double*edge,double z,double*out,int ext){
    M s{};int j=0;for(int i=0;i<5;i++)for(int k=i+1;k<5;k++)s[i][k]=s[k][i]=edge[j++];
    Row v{};event(s,z,v,ext);for(int i=0;i<18;i++)out[i]=v[i];
}
R pow2(R a){return a*a;}
R gate(R q){
    if(q<=1)return 1;if(q>=2)return 0;
    return (2-q)*(2-q)*(2*q-1);
}
R nearest(R a,R b,R c,int i){
    R m=min({a,b,c});
    R w[3]={gate(a/m),gate(b/m),gate(c/m)};
    return w[i]/(w[0]+w[1]+w[2]);
}
// Chart A has separate roots, B has two edges from one root, C is a chain.
R chart(int type,const R*e,R t,R u,R c,R d,R cd,M&s){
    R y=type?t*u:u;
    R l=sqrtl(t)*c,k=sqrtl(y)*d,m=sqrtl(t*y)*cd;
    R x0=t,x1=1+t-2*l,y0,y1,w;
    if(type==0){y0=1+y+2*k;y1=y;w=x1+y+2*k-2*m;}
    else if(type==1){y0=y;y1=1+y-2*k;w=t+y-2*m;}
    else {y0=t+y+2*m;y1=x1+y+2*m-2*k;w=y;}
    R f=1+x0+x1,g=1+y0+y1;
    R a=min({x0,x1,R(1)})/f,b=min({y0,y1,R(1)})/g;
    R chain=gate(16*w/(f*g*min(a,b)));
    R W=nearest(x0,x1,1,0);
    if(type==2)W*=chain/2;
    else W*=(1-chain)*nearest(y0,y1,1,type?0:1);
    if(type==1)W*=gate(u)/(gate(u)+gate(1/u));
    if(!W)return 0;
    for(int i=0;i<5;i++)for(int j=0;j<i;j++)s[i][j]=s[j][i]=e[i]*e[j];
    s[3][0]=s[0][3]*=x0;s[3][1]=s[1][3]*=x1;
    s[4][0]=s[0][4]*=y0;s[4][1]=s[1][4]*=y1;
    s[3][4]=s[4][3]*=w;
    R p[10],high=0;int n=0;
    for(int i=0;i<5;i++)for(int j=0;j<i;j++)for(int k=0;k<j;k++){
        p[n]=s[i][j]*s[i][k]*s[j][k];
        high=max(high,p[n]);n++;
    }
    if(high>=2*p[0])return 0;
    R L=0;for(auto v:p)L+=gate(high/v);
    return 60*W*gate(high/p[0])/L;
}
API void sample(int count,int type,double*in,double target,double scale,int ext,double*out){
    for(int it=0;it<count;it++,in+=9,out+=19){
        R e[5],jac=6;
        int perm=min(5,int(in[0]*6));R x=in[0]*6-perm,y=in[1];
        int i=perm%3,j=(i+1+perm/3)%3;
        e[i]=1;e[j]=x;e[3-i-j]=x*y;
        for(int i=3;i<5;i++){
            R upper=(i==4&&type==2)?16:4;
            R z=in[i-1],den=upper-(upper-1)*z;
            e[i]=e[(i==4&&type==0)?1:0]*upper*z/den;
            jac*=upper/(z*den);
        }
        jac/=x*y;
        R z0=in[4],z1=in[5],d0=5-4*z0,d1=5-4*z1;
        R t=2*z0/d0,u=2*z1/d1;jac*=25/(z0*z1*d0*d1);
        R th=pi*in[6],ph=pi*in[7],v=(1-cosl(pi*in[8]))/2;
        R c=cosl(th),d=cosl(ph),p=sinl(th)*sinl(ph),H=v*(1-v),L=logl(scale);
        R G=pi/(2*sqrtl(H)),lg=logl(H);
        int m=type?2:1;
        R energy=pow2(e[0]*e[1]*e[2]*e[3]*e[4]);
        R volume=energy*(type?t:1)*t*u;
        R lin=logl(volume)+2*logl(4*p)-1+(m+1)*L/2;
        R quad=.5L-7*pi*pi/12-(m*m+1)*L*L/24;
        Row r{};R wt=0;
        for(int a=0;a<2;a++)for(int b=0;b<2;b++){
            R T=t*(a?scale:1),U=u*(b?scale:1);
            if(T>=2||U>=2)continue;
            R q=energy*T*(type?T:1)*U;
            for(int k=0;k<3;k++){
                R h=k==0?0:k==1?v:1;
                M s{};
                R W=chart(type,e,T,U,c,d,c*d+(2*h-1)*p,s);
                if(!W)continue;
                R sign=(a==b?1:-1)*q*W;
                if(k!=1){
                    R vol=s[0][1]+s[0][2]+s[0][3]+s[0][4]+s[1][2]+s[1][3]+s[1][4]+s[2][3]+s[2][4]+s[3][4];
                    if(!a&&!b)wt+=sign/(2*powl(vol,5));
                }
                if(!target)continue;
                Row f{};event(s,target,f,ext);
                if(k!=1)for(int c=0;c<18;c++)r[c]+=sign*f[c]/2;
                sign*=G*(k==0?v-1:k==1?1:-v);
                for(int c=0;c<18;c+=3){
                    r[c+1]+=sign*f[c];r[c+2]+=sign*(f[c+1]+lg*f[c]);
                }
            }
        }
        Row val{};mult(val,r,jac/(m*L*L),lin,quad);
        for(int a=0;a<18;a++)out[a]=val[a];
        out[18]=jac*wt;
    }
}

