// Pair-resolved positive chart. The archive and independent legacy
// kernels are supplied by v20np5_bulk.py. Single thread per shared library.
#include "v20bulk.cpp"
#include "v20np5_guard.hpp"
#ifndef NP5_COLOR
#define NP5_COLOR 2
#endif
#if NP5_COLOR != 2
#include "v20np5b_pair.hpp"
#endif
namespace b5 {
constexpr int color=NP5_COLOR,tricol=color==2?3:color;
constexpr int factor=color==2?1:48;
using Q=__float128;
struct Table {
    int n5=0,n4=0;
    struct Row5{int m,d,k;double w;};
    Row5 a[np5guard::nk];
    struct Row4{int m,j;double w;};
    Row4 b[fast0::Compact::N4];
    Table(){
        for(int k=0;k<np5guard::nk;k++)if(rr::wt5[k][3*color]){
            double w=rr::wt5[k][3*color];
            a[n5++]={rr::pair5[k][0],rr::pair5[k][1],k,factor==1?w:round(w*factor)};
        }
        for(int k=0;k<fast0::Compact::N4;k++)if(rr::mixidx[k][1]%3==0&&rr::mixidx[k][1]<18){
            b[n4++]={rr::mixidx[k][0],rr::mixidx[k][1]/3,rr::mixval[k]};
        }
    }
};
static const Table table;
struct Stats{R err=0,pre=0,pr5=0,pr4=0,sz=0;};
#pragma GCC push_options
#pragma GCC optimize("Ofast")
static void dots(const rr::M&s,double*values){
    using namespace rr;
    alignas(64) static double num[np5guard::nm][120],den[np5guard::nd][120];
    alignas(64) double a[11][120],u[32]={};
    np5guard::masses(u,s);
    for(int l=0;l<120;l++){
        for(int j=0;j<10;j++)a[j][l]=u[perm5[l][j]];
        a[10][l]=1;
    }
    for(int k=0;k<np5guard::nm;k++){
        auto&m=mon5[k];for(int l=0;l<120;l++)num[k][l]=(a[m[0]][l]*a[m[1]][l])*(a[m[2]][l]*a[m[3]][l]);
    }
    for(int l=0;l<120;l++)for(int k=0;k<np5guard::nd;k++){
        auto&d=den5[l][k];den[k][l]=1/((u[d[0]]*u[d[1]])*(u[d[2]]*u[d[3]])*(u[d[4]]*u[d[5]]));
    }
    for(int i=0;i<table.n5;i++){
        auto&x=table.a[i];auto&b=num[x.m];auto&d=den[x.d];
        double v=0;for(int l=0;l<120;l++)v+=b[l]*d[l];
        values[i]=v*x.w;
    }
}
#pragma GCC pop_options
static R five(const rr::M&s,R scale,Stats&st,R tol){
    double val[np5guard::nk]; dots(s,val);
    R a=0,sz=0;
    for(int k=0;k<table.n5;k++){a+=R(val[k]);sz+=abs(R(val[k]));}
    const R err=5.e-14L;
    scale/=120*factor;
    R e=sz*abs(scale)*err;
    st.pre+=e;
    if(isfinite(e)&&e<tol){st.err+=e;return a*scale;}
    Q q[32]={},sum=0;
    np5guard::masses(q,s);
    a=0;
    for(int k=0;k<table.n5;k++){
        R m=abs(R(val[k])*scale)*err;
        if(isfinite(m)&&m<tol/table.n5){a+=R(val[k]);st.err+=m;continue;}
        Q v=0;
        for(int l=0;l<120;l++)v+=np5guard::mono(q,l,table.a[k].k);
        sum+=v*table.a[k].w;
        st.err+=abs(R(v)*scale*table.a[k].w)*4.e-30L;
        st.pr5++;
    }
    return R((sum+a)*scale);
}
template<class T> static R four(const rr::M&s,int l,R scale,R&size){
    using namespace rr;
    int I[4],n=0;
    for(int i=0;i<5;i++)if(i!=l)I[n++]=i;
    T X[6],B[6];n=0;
    for(int a=0;a<4;a++)for(int b=a+1;b<4;b++){
        int i=I[a],j=I[b];X[n]=s[i][j]; B[n++]=rr::E(s,i,j,l);
    }
    T res=0,est=0;
    for(auto&p:order4){
        T x[7],d[16]={},v[6]={},w[6]={};x[6]=d[0]=1;n=0;
        for(int i=0;i<4;i++)for(int j=i+1;j<4;j++){
            x[n]=X[p[n]];int pair=(1<<i)|(1<<j);
            for(int a=1;a<16;a++)if((a&pair)==pair)d[a]+=x[n];
            n++;
        }
        T t4[fast0::Compact::C4];
        for(int i=0;i<fast0::tab.nc;i++){
            int k=fast0::tab.ce[i];auto&a=code4[k];
            t4[k]=x[a[4]]*x[a[5]]*x[a[6]]/(d[a[0]]*d[a[1]]*d[a[2]]*d[a[3]]);
        }
        for(int i=0;i<table.n4;i++){
            auto&x=table.b[i];T t=x.w*t4[x.m];v[x.j]+=t;w[x.j]+=t>0?t:-t;
        }
        for(int k=0;k<6;k++)for(int j=0;j<6;j++)if(mix4[k][color][j]){
            T y=B[p[k]]*mix4[k][color][j];res-=y*v[j];est+=(y>0?y:-y)*w[j];
        }
    }
    size=R(est)*abs(scale)/120;
    return R(res*(scale/120));
}
static R soft(const rr::M&s,int l,R scale,Stats&st,R tol){
    R a=0,v=four<double>(s,l,scale,a),e=a*3.e-13L;
    st.pre+=e;
    if(!(e<tol)){st.pr4++;v=four<R>(s,l,scale,a);e=a*1.5e-16L;}
    if(!(e<tol)){st.pr4++;v=four<Q>(s,l,scale,a);e=a*3.e-31L;}
    st.err+=e;
    return v;
}
// The nested and triple limits have only a gluon-cluster parent in FAA.
struct Poly {
    struct Term{int r,s,v,c;R d;};
    int n[2][2]={};
    Term a[2][2][3000];
    Poly(){
        for(auto&z:tc::num)if(z.i==tricol&&!z.h){
            for(int k=0;k<2;k++)if(!k||!z.v)a[z.n][k][n[z.n][k]++]={z.r,z.s,z.v,z.c,z.d};
        }
    }
    R operator()(int q,R r,R s,R v,R c)const{
        int k=v==0;
        R A[24],B[24],C[24],D[24];
        A[0]=B[0]=C[0]=D[0]=1;
        for(int i=1;i<24;i++){
            A[i]=A[i-1]*r;B[i]=B[i-1]*s;C[i]=C[i-1]*v;
            D[i]=k?(i==2?.5L:0):D[i-1]*c;
        }
        R sum=0;
        for(int i=0;i<n[q][k];i++){
            auto&z=a[q][k][i];sum+=z.d*A[z.r]*B[z.s]*C[z.v]*D[z.c];
        }
        return sum;
    }
};
static const Poly poly;
#include "v20np5b_face.hpp"
#include "v20np5b_transport.hpp"
static R beam3(R p,R a,R b,int m){
    auto v=hard(p,a,b,m);
    return color==2?v[0]:v[1]+v[2];
}
static R tri(int j,const ::E&e,R u,R cd,int m,bool fresh){
    if((m&6)!=6)return 0;
    R r=e[3]/e[0],s=e[4]/e[0],v=sqrt(u),P=1+r+s;
    R high=max({1.L,r*r,s*s});
    if(high>=2&&!fresh)return 0;
    R rho=fresh?1:rr::gate(high)/(rr::gate(high)+rr::gate(high/(r*r))+rr::gate(high/(s*s)));
    R x=j==1?u:1+u+2*v*cd,y=j==1?1+u-2*v*cd:u;
    R Z=rr::gate(8*y/min(1.L,x));
    R W=rho*(j==2?3*Z:6*(1-Z)*rr::gate(u)/(rr::gate(u)+(u>0?rr::gate(1/u):0)));
    if(!W)return 0;
    R b[3]={1,r,s},D[3][3]={{0,1,x},{1,0,y},{x,y,0}};
    if(m==31){
        R B=(1+r)*(1+s)*(r+s),C=sq(r+s*x+r*s*y)*P*P*P;
        R A=j==1?y:x,den=color==2?-8*sq(A*B)*C*P:color==1?8*sq(A*B)*C:-8*A*B*C;
        return W*beam3(e[0]*P,e[1],e[2],m)*poly(j-1,r,s,v,cd)/den;
    }
    int sel=__builtin_popcount(m)==4?2:4;
    int h=__builtin_ctz(sel==2?31-m:m-6);if(h)h-=2;
    int a=(h+1)%3,d=(h+2)%3;
    R mass=(sel==2?b[a]+b[d]:b[h])*e[0],w=beam3(mass,e[1],e[2],m);
    if(u){
        if(fresh)return tri_new(D[h][a],D[h][d],D[a][d],b[a],b[d],b[h],w,W,u,sel);
        // The selected non-R rows do not access any polynomial entry.
        static tc::Num blank(0,1,1,0);
        tc::V q{};tc::value(j-1,r,s,v,cd,blank,q,8*(h+1)+sel);
        return w*q[2*tricol];
    }
    auto close=[&](int i,int k){return !D[i][k];};
    if(sel==2){
        R A=b[a]+b[d],X=b[a]*b[d]/sq(A);
        R f=close(d,h)?0:exp(-rr::cut*b[h]/b[a]);
        R g=close(a,h)?0:exp(-rr::cut*b[h]/b[d]);
        R k=close(a,d)?0:f+g;
        if(color!=2)return single_tri(w,W,b[a],b[d],f,g,k);
        return -w*W*sq(1-X)*(f+g+k)/3;
    }
    R t=b[a],q=b[d],f=exp(-rr::cut*t/b[h]),g=exp(-rr::cut*q/b[h]);
    R M=f*g,N;
    if(close(a,d)){
        R X=t*q/sq(t+q);M=0;
        N=2*(f*exp(-rr::cut*q/t)+g*exp(-rr::cut*t/q)-f*g*sq(1-X));
    }else N=close(h,a)?f*(exp(-rr::cut*q/t)-g):g*(exp(-rr::cut*t/q)-f);
    return w*W*(color==2?4*M+2*N:color==1?2*N:4*M)/6;
}
static R unitb(int j,const ::E&e,R t,R u,R c,R d,R cd,int m,R tol,Stats&st,bool fresh,const rr::M&D,R angular_w){
    if(!t&&j)return tri(j,e,u,cd,m,fresh);
    if(!t&&!u)return fresh?separate(e,m):flagA(e)[color];
    if(fresh&&!u)return pair_new(!j?1:j==1?0:3,e,t,c,m);
    if(fresh&&!t){
        ::E a=e;swap(a[0],a[1]);swap(a[3],a[4]);
        return pair_new(1,a,u,-d,(m&4)|((m&9)<<1)|((m&18)>>1));
    }
    if(!t||!u)return unit(j,e,t,u,c,d,cd,1)[color];
    rr::M s{}; R w=fresh?angular_w:rr::chart(j,e.data(),t,u,c,d,cd,s);
    if(fresh)for(int i=0;i<5;i++)for(int k=0;k<i;k++)s[i][k]=s[k][i]=D[i][k]*e[i]*e[k];
    if(!w)return 0;
    R H=0;for(int i=0;i<5;i++)for(int k=0;k<i;k++)if(m>>i&m>>k&1)H+=s[i][k];
    R a=w*t*u*(j?t:1)*sq(e[0]*e[1]*e[2]*e[3]*e[4])*measured/(H*H*H);
    if(m==31)return five(s,a,st,tol);
    if(__builtin_popcount(m)==4)return soft(s,__builtin_ctz(31-m),a,st,tol);
    rr::Row v{};rr::jet(s,m,H,v,1);return a*v[3*color];
}
struct Input{
    int chart,i,j;
    ::E e;
    R t,u,z,w,cutT,cutU,tol;
    int mode=0;
    R power=0;
};
static void fixed(const Input&f,int h,R c,R d,R cd,R*parts,Stats&st){
    int i=f.i,j=f.j;
    R t=h&2?0:f.t,u=h&1?0:f.u;
    auto D=metric(f.chart,t,u,c,d,cd);
    R g=D[i][j];if(g<=0)return;
    R z=f.z,w=f.w,bar=1-z;
    bool fresh=f.mode>=3;
    R angular_w=fresh&&!h?angular(f.chart,D,u):1;
    if(!angular_w)return;
    int pivot=-1;
    ::E active=f.e,absent=f.e,J{},K{};
    if(f.mode){
        for(int l=0;l<5;l++)if(f.e[l]<0)pivot=l;
        R A=D[i][pivot],B=D[j][pivot];
        if(!(A*B>0))return;
        active[pivot]=absent[pivot]=1;
        for(int l=0;l<5;l++)if(l!=i&&l!=j&&l!=pivot){
            R a=D[i][l]/A,b=D[j][l]/B,d=D[pivot][l]*g/(A*B);
            R M=max(a,b);
            R lo=max(M,sqrt(a*b));
            R L=max(sqrt(a*b),M/(9/bar-1));
            if(fresh)L=0;
            R S=max({M,sqrt(a*d)*bar/(w*z),sqrt(b*d)*bar/((1-w)*z)});
            if(f.mode==2){
                R U=(j<3&&l>=3)?w:1,V=(i<3&&l>=3)?1-w:1;
                S=max({M,sqrt(a*d)*bar/(U*z),sqrt(b*d)*bar/(V*z)});
            }
            R H=lo*powl(S/lo,f.power);
            R v=f.e[l];
            J[l]=1/(1-v+v*L/H);K[l]=1/(1-v);
            active[l]=v*J[l]/H;absent[l]=v*K[l]/H;
        }
    }
    for(int m=0;m<32;m++){
        if(!(m>>i&m>>j&1)||__builtin_popcount(m)<3)continue;
        if(!t&&f.chart&&(m&6)!=6)continue;
        if(f.mode&&!(m>>pivot&1))continue;
        R U=0,V=0,W=0,jac=1;
        ::E e=active;
        if(f.mode)for(int l=0;l<5;l++)if(l!=i&&l!=j&&l!=pivot){
            if(m>>l&1)jac*=J[l];
            else {jac*=K[l];e[l]=absent[l];}
        }
        for(int k=0;k<5;k++)if(k!=i&&k!=j&&(m>>k&1)){
            U+=D[i][k]*e[k];V+=D[j][k]*e[k];
            for(int l=0;l<k;l++)if(l!=i&&l!=j&&(m>>l&1))W+=D[k][l]*e[k]*e[l];
        }
        if(U<=0||V<=0)continue;
        R delta=z-g*W/(U*V);if(delta<=0)continue;
        e[j]=w*U*delta/(bar*g);e[i]=(1-w)*V*delta/(g*(bar+w*delta));
        chosen=m;
        measured=jac*delta/(2*bar*z*z*(bar+w*delta));
        if(fresh)measured*=partition(D,e,i,j,pivot,m,f.mode);
        R a=unitb(f.chart,e,t,u,c,d,cd,m,f.tol,st,fresh,D,angular_w);
        parts[5-__builtin_popcount(m)]+=a;st.sz+=abs(a);
        if(fresh&&(h==1||h==2)&&a){
            Logs b;
            if(h==1)b=pair_log(!f.chart?1:f.chart==1?0:3,4,e,D,f.chart?t:1,i,j,m,f.mode);
            else if(!f.chart)b=pair_log(0,3,e,D,1,i,j,m,f.mode);
            else b=triple_log(f.chart,e,u,cd,i,j,m,f.mode);
            parts[3]+=a*b.original;parts[4]+=a*b.same;
        }
    }
}
}
API void np5b(int n,double z,double*data,double*out,int full,int spin,double tol,int mode,double power){
    moment=chosen=0;
    for(int it=0;it<n;it++,data+=16,out+=21){
        b5::Input f{int(data[0]),int(data[1]),int(data[2]),{},data[8],data[9],z,data[12],data[13],data[14],tol/data[15]};
        for(int k=0;k<5;k++)f.e[k]=data[3+k];
        f.mode=mode;f.power=power;
        b5::Stats st;
        R p[4][5]={};
        bool T=f.t<f.cutT,U=f.u<f.cutU;
        int nt=T||full?spin:1,nu=U||full?spin:1;
        if(spin==3){nt=f.t<.03L?4:min(nt,2);nu=f.u<.03L?4:min(nu,2);}
        for(int k=0;k<nt;k++)for(int l=0;l<nu;l++){
            R x=data[10]+k*rr::pi/2,y=data[11]+l*rr::pi/2;
            R c=cos(x),d=cos(f.chart?x+y:y),cd=cos(f.chart?y:x-y);
            if(full<2)b5::fixed(f,0,c,d,cd,p[0],st);
            if(!l&&full<2&&(full||U))b5::fixed(f,1,c,d,cd,p[1],st);
            if(!k&&(full||T))b5::fixed(f,2,c,d,cd,p[2],st);
            if(!k&&!l&&(full||T&&U))b5::fixed(f,3,c,d,cd,p[3],st);
        }
        R v[4]={};
        for(int i=0;i<4;i++)for(int k=0;k<3;k++){
            R a=p[i][k]/((i&2?1:nt)*(i&1?1:nu));
            out[i*3+k]=a;v[i]+=a;
        }
        out[12]=v[0]-U*v[1]-T*v[2]+(T&&U)*v[3];
        out[13]=st.err;out[14]=st.pre;out[15]=st.pr5;out[16]=st.pr4;
        for(int i=0;i<2;i++){out[17+i]=p[1][3+i]/nt;out[19+i]=p[2][3+i]/nu;}
    }
    chosen=0;
}
// Independent original-gauge comparison where its partition is nonzero.
// data = chart, i,j,mask,E[5],t,u,theta,phi.
API void np5b_compare(int n,double*data,double*out,int mode,int ext){
    moment=chosen=0;
    for(int it=0;it<n;it++,data+=13,out+=8){
        int j=data[0],a=data[1],b=data[2],m=data[3];
        ::E e{};for(int i=0;i<5;i++)e[i]=data[4+i];
        R t=data[9],u=data[10],x=data[11],y=data[12];
        R c=cos(x),d=cos(j?x+y:y),cd=cos(j?y:x-y);
        auto D=metric(j,t,u,c,d,cd);
        b5::Logs L{};
        if(!u&&t)L=b5::pair_log(!j?1:j==1?0:3,4,e,D,j?t:1,a,b,m,mode);
        if(!t&&u)L=j?b5::triple_log(j,e,u,cd,a,b,m,mode):b5::pair_log(0,3,e,D,1,a,b,m,mode);
        R chi=b5::partition(D,e,a,b,3-a-b,m,mode);
        R r[10],high=0;int p=0;
        for(int i=0;i<5;i++)for(int k=0;k<i;k++)for(int l=0;l<k;l++){
            r[p]=sq(e[i]*e[k]*e[l])*D[i][k]*D[i][l]*D[k][l];high=max(high,r[p++]);
        }
        R den=0;for(R a:r)if(a)den+=rr::gate(high/a);
        R rho=rr::gate(high/r[0])/den;
        chosen=m;measured=1;
        R A=t&&u?b5::angular(j,D,u):1;
        b5::Stats st;
        R q=b5::unitb(j,e,t,u,c,d,cd,m,1.e-12L,st,true,D,A);
        R old=np5guard::guarded(j,e,t,u,c,d,cd,ext)[b5::color];
        out[0]=q;out[1]=old;out[2]=rho;out[3]=chi;out[4]=L.original;
        out[5]=L.same;out[6]=st.err;out[7]=A;
    }
    chosen=0;
}
// Universal triple residue on the old reference, after integrating the
// three-body hard EEC. All seven cluster masks are important in this gauge.
API void np5b_tri(int n,int chart,double*data,double*out){
    moment=0;measured=1;
    for(int it=0;it<n;it++,data+=4,out+=2){
        R r=data[0],s=data[1],u=data[2],cd=data[3];
        ::E e{1,1,1,r,s};
        R high=max({1.L,r*r,s*s});
        R rho=rr::gate(high)/(rr::gate(high)+rr::gate(high/(r*r))+rr::gate(high/(s*s)));
        R a=0,b=0;
        for(int m:{31,30,23,15,7,14,22}){
            chosen=m;
            R P=0;for(int h:{0,3,4})if(m>>h&1)P+=e[h];
            R v=b5::tri(chart,e,u,cd,m,true)*rho/b5::beam3(P,1,1,m);
            if(!v)continue;
            auto q=b5::triple_log(chart,e,u,cd,1,2,m,3);
            a+=v*q.original;b+=v*(q.original-q.same);
        }
        out[0]=a;out[1]=b;
    }
    chosen=0;
}
