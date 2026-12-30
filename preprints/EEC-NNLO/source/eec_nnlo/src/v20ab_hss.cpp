// Angularly projected four-body H_SS. The Python generator inserts integer polynomials.
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <quadmath.h>
#ifdef QUAD
using R=__float128;
#define LOG logq
#define LOG1P log1pq
#define SQRT sqrtq
#define FROM(s) strtoflt128(s,nullptr)
#else
using R=long double;
#define LOG logl
#define LOG1P log1pl
#define SQRT sqrtl
#define FROM(s) strtold(s,nullptr)
#endif
// INSERT_HSS
static const R Z2=R(1.64493406684822643647241516664602518922Q);
static R li2(R x){
   if(x>R(.5))return Z2-LOG(x)*LOG1P(-x)-li2(1-x);
   R t=-LOG1P(-x),q=0;
#ifdef QUAD
   int n=17;
#else
   int n=10;
#endif
   for(;n>=0;n--)q=li2b[n]+t*t*q;
   return t*(1+t*(t*q-R(.25)));
}
struct ex {int a,b,c;};
static ex operator+(ex x,ex y){return {x.a+y.a,x.b+y.b,x.c+y.c};}
static ex operator-(ex x,ex y){return {x.a-y.a,x.b-y.b,x.c-y.c};}
static ex minex(ex x,ex y){return {std::min(x.a,y.a),std::min(x.b,y.b),std::min(x.c,y.c)};}
struct node {R x,w,l,v;};
struct moment {
  node x,y,z;
  R L(R a,ex p){return LOG(a)+p.a*x.l+p.b*y.l+p.c*z.l;}
  R prod(R a,ex p,R b,ex q){
    return L(a,p)*L(b,q)+p.a*q.a*x.v+p.b*q.b*y.v+p.c*q.c*z.v;
  }
  R Li2ref(R x,R y,ex p,ex q){
    // Return Li2(x). If 1-x=y carries a monomial, first use the reflection identity.
    return (q.a||q.b||q.c)?Z2-li2(y)-prod(x,p,y,q):li2(x);
  }
};
static R eval(int chart,R z,R q,node v,node w,node h,bool check){
    const bool high=chart>=2;
    auto powers=[&](int row){const int *d=mpow[chart][row];return ex{d[0],d[1],d[2]};};
    const ex Xp=powers(0),rp=powers(1),wp=powers(2),O{0,0,0};
    const ex tp=high?O:wp,sp=high?wp:O;
    auto mon=[&](ex e){return (e.a?v.x:1)*(e.b?w.x:1)*(e.c?h.x:1);};
    R X=q*mon(Xp),r=mon(rp)/2,s=mon(wp)/2,t=high?1-s:s;
    if(!high)s=1-t;
    R D=1-z*X,Y=(1-X)/D,g=z*X*Y,d=1-g,R1=1-g*t,S=s*R1,u=g*t*t;
    R a=t*(g+d*r),b=t*(1-d*r),A=t*(g*s+d*r),B=t*(R1-d*r),xa=1-a,xb=s+t*d*r;
    R det=-t*t*d*d;
    R n[16];
    if(high)pol1(A,xb,u,n);else pol0(a,b,u,n);
    R w0=6*(1-z)*X*Y/(d*d),w1=1-w0;
    R C[8];
    R common=a*a*b*b;
    C[0]=(w0*n[0]/3+w1*n[8])/(common*A*B*xa*xb*det);
    C[1]=(w0*n[1]/3+w1*n[9]/det)/(a*a*b*A*A*xa*xa);
    C[2]=(w0*n[2]/3+w1*n[10]/det)/(a*b*b*B*B*xb*xb);
    C[3]=(w0*n[3]/3+w1*n[11])/(common*det*det);
    C[4]=(w0*n[4]/3+w1*n[12])/(common*det*det*A*A*B*B);
    C[5]=(w0*n[5]/3+w1*n[13])/(a*b*det*det*t*d);
    C[6]=(w0*n[6]/3+w1*n[14]/det)/(a*a*b);
    C[7]=(w0*n[7]/3+w1*n[15]/det)/(a*b*b);
    moment M{v,w,h};
    ex up=Xp+tp+tp,ap=tp+minex(Xp,rp),bp=tp;
    ex Ap=tp+minex(Xp+sp,rp),Bp=tp,xbp=minex(sp,rp);
    R V=C[0]+C[1]*M.L(a,ap)+C[2]*M.L(b,bp)+C[3]*M.L(S,sp)+C[4]*M.L(u,up);
    R TC=2*(M.Li2ref(t,s,tp,sp)-li2(g*t))+M.prod(u,up,s/R1,sp);
    R Ra=M.Li2ref(xa,a,O,ap)-M.Li2ref(A/a,u/a,Ap-ap,up-ap)+M.prod(a,ap,S,sp)-M.prod(u,up,S,sp)/2;
    R Rb=M.Li2ref(xb,b,xbp,bp)-M.Li2ref(B/b,u/b,Bp-bp,up-bp)+M.prod(b,bp,S,sp)-M.prod(u,up,S,sp)/2;
    V+=C[5]*TC+C[6]*Ra+C[7]*Rb;
    if(check)return V;
    R jac=X*r*(high?s:t)/(v.x*w.x*h.x);
    return 2*t*t*t*X*Y*d/(z*D)*jac*V*v.w*w.w*h.w;
}
extern "C" __attribute__((visibility("default"))) void hss(const char* zz,int N,const char** table,const char** maps,char* result){
    R z=FROM(zz),q=1/(1+SQRT(1-z));
    const bool check=N<0;
    if(check)N=-N;
    node *v=new node[N];
    for(int i=0;i<N;i++){
        R a=FROM(table[4*i]),w=FROM(table[4*i+1]),l=FROM(table[4*i+2])/w,b=FROM(table[4*i+3])/w;
        v[i]={a,w,check?0:l-LOG(a),check?0:b-l*l};
    }
    node *m=new node[3*N];
    for(int c=0;c<7;c++){
        for(int axis=0;axis<3;axis++){
            R scale=FROM(maps[3*c+axis]);
            for(int i=0;i<N;i++){
                node a=v[i];
                R den=scale+(1-scale)*a.x;
                a.x/=den;a.w*=scale/(den*den);
                m[axis*N+i]=a;
            }
        }
        R ans=0,carry=0;
        if(check)ans=eval(c,z,q,v[0],v[1],v[2],true);
        else for(int i=0;i<N;i++)for(int j=0;j<N;j++)for(int k=0;k<N;k++){
            R a=eval(c,z,q,m[i],m[N+j],m[2*N+k],false)-carry;
            R t=ans+a;
            carry=(t-ans)-a;ans=t;
        }
        quadmath_snprintf(result+60*c,60,"%.34Qg",(__float128)ans);
    }
    delete [] v;delete [] m;
}
