// Identical-line real correction. Measured-pair angular flow and local
// one- and three-particle subtractions are integrated over a common event.
#include <algorithm>
#include <cmath>
#include <array>
#include "v20ident_data.hpp"
#ifdef _WIN32
#define API extern "C" __declspec(dllexport)
#else
#define API extern "C"
#endif
namespace exchange5 {
#ifdef WIDE
using R=long double;
#else
using R=double;
#endif
using std::sqrt;
using std::cos;
using std::sin;
using std::abs;
using std::max;
using std::min;
using std::array;
constexpr R pi=3.141592653589793238462643383L;
inline R sq(R x){return x*x;}
inline R cube(R x){return x*x*x;}
struct Vec {
    R x,y,z;
    Vec operator+(Vec b)const{return {x+b.x,y+b.y,z+b.z};}
    Vec operator-(Vec b)const{return {x-b.x,y-b.y,z-b.z};}
    Vec operator*(R a)const{return {a*x,a*y,a*z};}
    R operator*(Vec b)const{return x*b.x+y*b.y+z*b.z;}
    Vec unit()const{return *this*(1/sqrt(*this * *this));}
    Vec cross(Vec b)const{return {y*b.z-z*b.y,z*b.x-x*b.z,x*b.y-y*b.x};}
    R norm2()const{return *this * *this;}
};
struct Q {
    R e;Vec v;
    Q operator+(Q b)const{return {e+b.e,v+b.v};}
    Q operator-(Q b)const{return {e-b.e,v-b.v};}
    Q operator*(R s)const{return {e*s,v*s};}
    Vec n()const{return v*(1/e);}
};
using Event=array<Q,5>;
using M=array<array<R,5>,5>;
struct Row {
    R f,g;
    Row operator+(Row b)const{return {f+b.f,g+b.g};}
    Row operator-(Row b)const{return {f-b.f,g-b.g};}
    Row operator*(R a)const{return {f*a,g*a};}
};
inline R edge(const Q&a,const Q&b){return a.e*b.e*(a.n()-b.n()).norm2();}
M inv(const Event&p,int n){
    M s{};
    for(int i=0;i<n;i++)for(int j=0;j<i;j++)s[i][j]=s[j][i]=edge(p[i],p[j]);
    return s;
}
Row real5(const M&s) {
    R v[32]={};
    for(int i=0;i<5;i++)for(int j=0;j<i;j++)v[(1<<i)+(1<<j)]=s[i][j];
    for(int d:{7,13,14,22,23,28,29,30}){
        R h=0;
        for(int i=0;i<5;i++)for(int j=0;j<i;j++)if((d>>i&1)&&(d>>j&1))h+=s[i][j];
        v[d]=h;
    }
    R p[sizeof(mon)/sizeof(mon[0])];
    int j=0;
    for(auto&r:mon)p[j++]=v[r[0]]*v[r[1]]*v[r[2]]*v[r[3]];
    Row out{};
    for(auto&r:den){
        R a=0,c=0;
        for(int k=r[6];k<r[6]+r[7];k++){
            R t=p[wt[k][0]];a+=t*wt[k][1];c+=t*wt[k][2];
        }
        R f=1/(v[r[0]]*v[r[1]]*v[r[2]]*v[r[3]]*v[r[4]]*v[r[5]]);
        out=out+Row{a,c}*f;
    }
    return out*(1./512);
}
// E0=2 C40, with the unsymmetrized 12|14 routing.
R e4(const M&s){
    R a=s[0][1],b=s[0][2],c=s[0][3],d=s[1][2],h=s[1][3],f=s[2][3];
    R t=a+b+d,u=b+c+f,v=d+h+f,k=(a*f-c*d)*(a+c+d+f);
    return -(2*b*(a+d)*(c+f)/(t*u)+(k+b*h*(c-a-d-f))/(t*v)
              +(-k+b*h*(a-c-d-f))/(u*v)+2*h*(b*h-(a+c)*(d+f))/(v*v))/(d*f);
}
R split(R x,R y,R z,R d,R h,R f){
    R t=x+y,u=y+z,v=d+h+f,k=(x*f-z*d)*(x+z)+y*h*(z-x);
    return -(2*y*x*z/(t*u)+k*(z-x)/(t*u*v)+2*h*(y*h-(x+z)*(d+f))/(v*v))/(d*f);
}
Vec rotor(Vec a,R c,R sn,R phi){
    Vec ref=(abs(a.z)<.8?Vec{0,0,1}:Vec{1,0,0});
    Vec x=a.cross(ref).unit(),y=a.cross(x);
    return a*c+x*(sn*cos(phi))+y*(sn*sin(phi));
}
Event generate(const double*x,R&jac,int mode=0){
    // Q -> g + P ; P -> spectator 1 + K ; K -> 2,3,4.
    R H=x[0],r=x[1],w=r*r,h=x[2],f=.5*(1-cos(pi*R(x[3])))*(1-h),d=1-h-f;
    R e2=(1-f)/2,e3=(1-h)/2;
    R c=1-2*R(x[4]),st=2*sqrt(R(x[4])*(1-R(x[4])));
    Vec n2{st,0,c};
    R a=1-d/(2*e2*e3);
    Vec n3=rotor(n2,a,sqrt(max(R(0),1-a*a)),2*pi*R(x[5]));
    Q q2{e2,n2*e2},q3{e3,n3*e3},q4=Q{1,{}}-q2-q3;
    Event p{Q{(1-w)/2,{0,0,-(1-w)/2}},q2,q3,q4};
    for(int i=1;i<4;i++){
        Q u=p[i];
        R e=(u.e+u.v.z)/2,v=w*(u.e-u.v.z)/2;
        p[i]={e+v,{r*u.v.x,r*u.v.y,e-v}};
    }
    R theta=4*R(x[6]);
    int m=min(int(theta),3);
    theta-=m;
    if(mode>0)m=mode-1;
    R z=theta*theta;
    Vec g=rotor(p[m].n(),1-2*z,2*theta*sqrt(1-z),2*pi*R(x[7]));
    R wgt=0;
    for(int i=0;i<4;i++)wgt+=1/sqrt((p[i].n()-g).norm2());
    jac=(1-H)*H*H*(1-w)*w*2*r*(1-h)*.5*pi*sin(pi*R(x[3]))*4/wgt;
    for(int i=0;i<4;i++){
        Q u=p[i];
        R s=g*u.v;
        p[i]={(u.e*(1+H)-s*(1-H))/2,
              u.v*sqrt(H)+g*(s*sq(1-sqrt(H))-u.e*(1-H))*.5};
    }
    p[4]={(1-H)/2,g*((1-H)/2)};
    return p;
}
struct Flow {
    Vec a,b;
    R A,B,wt;
    Event hard{};
    Vec map(Vec v)const{return v+a*(A*(a*v))+b*(B*(b*v));}
    R tangent2(Vec n,Vec v)const{
        Vec r=map(n),p=map(v);
        return (p-r*((p*r)/r.norm2())).norm2()/r.norm2();
    }
    Flow(const Event&p,int n,int i,int j,R z,int mode){
        wt=0;
        R t=(p[i].n()-p[j].n()).norm2()/4;
        if(z<0){
            A=B=0;a=b={};hard=p;
            wt=12*p[i].e*p[j].e*t*(1-t);return;
        }
        R lo=(mode&1)?.13L:.04L;
        R u=(t-lo)/(1-2*lo);
        if(u<=0||u>=1)return;
        R psi;
        if(mode&128)psi=30*sq(u*(1-u))/(1-2*lo);
        else{
            R v=std::exp(-abs(1/(1-u)-1/u));
            if(v==0)return;
            psi=v/sq(1+v)*(1/sq(u)+1/sq(1-u))/(1-2*lo);
        }
        R r=sqrt(sqrt(z*(1-t)/(t*(1-z))));
        a=(p[i].n()+p[j].n()).unit();
        b=(p[i].n()-p[j].n()).unit();
        A=1/r-1;B=r-1;
        R N=0,J=1;
        for(int k=0;k<n;k++){
            Vec g=map(p[k].v);R e=sqrt(g.norm2());
            N+=e;hard[k]={e,g};
            if(k!=i&&k!=j)J*=p[k].e/e;
        }
        for(int k=0;k<n;k++)hard[k]=hard[k]*(1/N);
        wt=2*hard[i].e*hard[j].e*psi*t*(1-t)/(z*(1-z))*J/(n==5?sq(cube(N))*N:n==4?sq(N)*cube(N):cube(N));
    }
};
// The normalized gluon energy lambda in the emitter-pair rest frame is held
// fixed. The angular direction is transported by the same full spatial flow.
Row antenna(const Event&p,const M&s,int i,int j,R z,int mode){
    if(mode&8)if(j==0||i==2)std::swap(i,j);
    R m=s[i][4]+s[j][4]+s[i][j],r=s[i][j]/m,l=1-r;
    Event a=p;
    a[j]=p[j]*(m/(s[j][4]+s[i][j]));
    a[i]=p[i]+p[4]+p[j]-a[j];
    Vec n=p[4].n();
    auto proj=[](Q u,Vec n){return u.e*(u.n()-n).norm2()/2;};
    R I=proj(a[i],n),J=proj(a[j],n),P=I+J,c=J/P;
    R result=0;
    for(int k=0;k<4;k++)for(int b=0;b<k;b++){
        Flow F(a,4,k,b,z,mode);
        if(!F.wt)continue;
        Vec nn=F.map(n);R d=sqrt(nn.norm2());nn=nn*(1/d);
        R I1=proj(F.hard[i],nn),J1=proj(F.hard[j],nn),P1=I1+J1;
        R v=J1/P1,u=I1/P1;
        M f=inv(F.hard,4);
        R jac=f[i][j]*sq(P/P1)/(m*cube(d));
        R x=l*u/(1-l*v),y=l*r*v/(1-l*v);
        R X=(2*r+x*x+y*y)/(x*y);
        if(mode&2) {
            R cut=(mode&16)?.005L:.035L;
            if(min(x,y)>=cut)continue;
        }
        R density=F.wt*jac*sq((1-l*c)/(1-l*v))/m;
        if(mode&512)result+=density;
        else result+=density*X*e4(f);
    }
    if(mode&512)return {result,0};
    return (std::abs(i-j)==2?Row{-1,-.5}:Row{1,.25})*result;
}
R triple(const Event&p,const M&s,R z,int mode){
    R H=1-2*p[4].e;
    R w=(s[1][2]+s[1][3]+s[2][3])/H;
    if((mode&4)&&w>((mode&32)?.01L:.0625L))return 0;
    R h1=s[0][1]+s[0][2]+s[0][3];
    Event a{p[0]*(H/h1),Q{1,{}}-p[4]-p[0]*(H/h1),p[4]};
    Vec n=a[1].n();
    Vec v[3];
    R x[3];
    for(int j=1;j<4;j++){
        x[j-1]=s[0][j]/h1;
        // Subtract the spectator component before taking the optical screen.
        // Otherwise its transverse component persists away from the face.
        Q u=p[j]-a[0]*(edge(p[j],a[1])/H);
        v[j-1]=(u.v-n*u.e)*(1/x[j-1]);
    }
    R out=0;
    for(int i=0;i<3;i++)for(int j=0;j<i;j++){
        Flow F(a,3,i,j,z,mode);
        if(!F.wt)continue;
        R Z[3];int l=0;
        for(int k=0;k<3;k++)for(int h=k+1;h<3;h++)
             Z[l++]=x[k]*x[h]*F.tangent2(n,v[k]-v[h]);
        if(mode&512){
            R length2=Z[0]+Z[1]+Z[2];
            out+=F.wt*sq(w/length2)/cube(F.map(n).norm2());
            continue;
        }
        R T=split(x[0],x[1],x[2],Z[0],Z[1],Z[2]);
        M f=inv(F.hard,3);
        R b=f[0][2],c=f[1][2];
        R B=(2*f[0][1]+b*b+c*c)/(b*c);
        out+=F.wt*B*T/cube(F.map(n).norm2());
    }
    return out;
}
struct Triple {Row r,c,t;};
Triple event(const Event&p,R z,int mode){
    auto s=inv(p,5);
    Triple t{};
    for(int i=0;i<5;i++)for(int j=0;j<i;j++){
        Flow F(p,5,i,j,z,mode);
        if(!F.wt)continue;
        if(mode&512)t.r.f+=F.wt;
        else t.r=t.r+real5(inv(F.hard,5))*F.wt;
    }
    for(int i=0;i<4;i++)for(int j=0;j<i;j++){
        t.c=t.c+antenna(p,s,i,j,z,mode);
    }
    t.t={triple(p,s,z,mode),0};
    return t;
}
}
using namespace exchange5;
API void ident(int n,double*x,double z,int mode,double*out){
    for(int k=0;k<n;k++){
        R jac;
        Event p=generate(x+8*k,jac);
        Triple t=event(p,z,mode);
        for(Row y:{t.r,t.c,t.t}){*out++=jac*y.f;*out++=jac*y.g;}
    }
}
API void ident_test(int n,double*x,double z,int mode,double*out){
    for(int k=0;k<n;k++){
        R jac;
        Event p=generate(x+8*k,jac);
        auto s=inv(p,5);
        for(int i=0;i<5;i++)for(int j=i+1;j<5;j++)*out++=s[i][j];
        Row v=real5(s);*out++=v.f;*out++=v.g;
        *out++=jac;
        Triple t=event(p,z,mode);
        for(Row y:{t.r,t.c,t.t}){*out++=y.f;*out++=y.g;}
        for(auto q:p){*out++=q.e;*out++=q.v.x;*out++=q.v.y;*out++=q.v.z;}
        *out++=0;
    }
}




