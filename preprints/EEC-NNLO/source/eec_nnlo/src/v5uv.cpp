// Three elliptic-coordinate patches, explicitly extracted endpoint jets.
// Compile after src/v5uvgen.py. All CDR trees, complete measurement, no slicing.
#define EXCH_LIBRARY
#include "exch.cpp"
#include <cassert>
#include <algorithm>
#ifdef FAST5
using real=double;
#else
using real=long double;
#endif
#include "v5uv.hpp"
using vec=std::array<real,16>;
inline real sq(real a){return a*a;}
inline bool soft(int i){return (i&1)!=0;}
struct Chart {
    real z,T;bool flip=false;
    Chart(real value):z(value),T(sqrtl(z)/(1+sqrtl(1-z))){}
    real s[6],unit[6],Z[6],W,L,XX,BY;
    int b,k;
    void prepare(int id,real X,real Y,real beta,real r){
        bool o=id==2;
        b=o?2:4;k=o?5:1;
        real ax=o?T*Y:T, t=X*ax, d=o?1:(id==0?Y:Y*beta);
        real al=pi/2*(o?beta:(id==0?beta:1)),th=o?al:al*Y;
        real c=cosl(th), sn=sinl(th);
        real B=sqrtl((1-t*c)*(1+t*c)),p=B*d,M=sqrtl(sq(p)+sq(ax));
        real rr=sq(t*c)+sq(X*p),den=(1+t*t)*(1+rr);
        real py=B*(o||id==0?1:beta), sy=o?sn:(Y==0?al:sn/Y);
        real dif=sq(py)+sq(ax*sy), plus=M+ax*c;
        real u0=sq(dif/plus)/den, v0=sq(plus)/den;
        XX=X*X;BY=o?Y*Y:sq(Y*Y);
        real u=XX*(o?1:BY)*u0,v=XX*v0;
        real m0=4*(1-z)/z*sq(T/(1-t*t)),m=XX*(o?BY:1)*m0;
        real D=sqrtl(sq(1-r)+4*r*(1-z+z*m)), x=2*(1-m)/(1+r+D),y=r*x;
        if (flip) std::swap(x,y);
        real g=z*x*y,A=x-g,C=y-g;
        real dm=8*(1-z)/z*T*(1+t*t)/((1-t*t)*sq(1-t*t));
        W=2*sq(x*y)*(flip?y:x)/D * dm*T*B*dif/(M*sq(1+rr));
        L=4*z*(1-z)*m0*sq(x*y*py*sy/(1+rr));
        real h[6]={g,A*u,A*(1-u),C*v,C*(1-v),m};
        real j[6]={g,A*u0,A*(1-u),C*v0,C*(1-v),m0};
        for(int i=0;i<6;i++){s[i]=h[i];unit[i]=j[i];}
        // Z_i is the crossing determinant of a complementary pair / (X^2 * Y^(b/2) if i=k).
        real zz=4*sq(ax/(1+t*t));
        Z[0]=Z[5]=A*C*(-4*M*T*c/den);
        real vm=o?(v0-zz):((sq(py)/(M+ax)-ax*sq(sy)/(1+c))*(plus+2*ax)
                   -4*ax*ax*XX*(sq(py)-sq(ax*sy))/(1+t*t))/den;
        Z[1]=Z[4]=A*C*(-vm+XX*u0*v0*(o?1:Y*Y));
        Z[2]=Z[3]=A*C*(zz-u0*(1-v)*(o?1:BY));
    }
    inline real yres(int a) const {return a==k?1:BY;}
    vec raw() const {
        vec out={};
        for(auto &g:G){
            real v[6],poly[8],dval[4];
            for(int j=0;j<6;++j)v[j]=s[g[j]];
            real U=v[1]+v[2]+v[5],V=v[3]+v[4]+v[5];
            real UV=1/sq(U*V);
            int a=g[0],f=g[5];
            bool inv=!soft(a);
            real w=UV/(unit[g[1]]*unit[g[2]]*unit[g[3]]*unit[g[4]]);
            gluon(v,poly);
            if(inv && XX==0){
                real lv[6];for(int j=0;j<6;j++)lv[j]=unit[g[j]]*(g[j]==k?BY:1);
                if(soft(g[1]))col2(lv,poly+4);else col3(lv,poly+4);
            }
            real gf=w*((a==k||f==k)?BY:1);
            real ga=w*(a==k?BY:1)/unit[f];
            if(inv&&XX!=0)ga/=XX;
            real spin=UV*sq(XX)*sq((soft(f)?1:XX)*Z[f]/unit[f])*yres(f)*(a==k?BY:1);
            direct(v,dval);
            real gd=UV*(soft(f)?XX:sq(XX))*yres(f)/unit[f];
            for(int j=0;j<4;++j){
                out[j]+=gf*poly[j];out[4+j]+=ga*poly[j+4];out[8+j]+=gd*dval[j];
            }
            out[4]+=spin;out[5]-=2*spin;out[6]+=spin;
            out[8]-=2*spin;out[9]+=2*spin;
        }
        for(auto &g:E){
            real v[6],q[4];
            for(int j=0;j<6;++j)v[j]=s[g[j]];
            real U=v[1]+v[2]+v[5],V=v[3]+v[4]+v[5],t=v[0]+v[1]+v[3];
            int a=g[3],f=g[5];
            real w=(soft(a)?1:XX)*(soft(f)?1:XX)*(a==k||f==k?1:BY)/(2*unit[a]*unit[f]*U*t*sq(V));
            exchq(v,q);
            for(int j=0;j<4;++j)out[12+j]+=q[j]*w;
        }
        return out;
    }
    vec operator()(int id,real X,real Y,real beta,real r){
        prepare(id,X,Y,beta,r);
        vec q=raw();
        flip=true;prepare(id,X,Y,beta,r);vec alt=raw();flip=false;
        for(int j=0;j<16;j++)q[j]+=alt[j];
        real a=1-logl(L),c=.5L-pi*pi/3;
        real p[4]={1,a,c+a*a/2,real(1.L/3-8*1.2020569031595942854L/3)+c*a+a*a*a/6};
        for(int i=0;i<16;i+=4)for(int j=3;j>=0;--j){
           real v=0;
           for(int u=0;u<=j;u++)v+=p[j-u]*q[i+u];
           q[i+j]=v*W;
        }
        return q;
    }
};
std::vector<Point> map5(int n,int a){
    auto u=gauss(n);
    for(auto &p:u){
        R x=p.x,y=p.y;
        if(a==-3){p.x=x*x*x*(1+3*y+6*y*y);p.w*=30*x*x*y*y;}
        if(a==-2){p.x=x*x*(1+2*y);p.w*=6*x*y;}
        if(a>1){p.x=powl(x,a);p.w*=a*p.x/x;}
        p.y=1-p.x;
    }
    return u;
}
using total=std::array<R,16>;
void quadrature(R z,int n,int power,int scheme){
    auto g=map5(n,power),u=map5(n,scheme),a=map5(n,4);
    Chart node(z);
    total corner={},edgeX={},edgeY={},bulk={};
    for(int id=0;id<3;id++){
        R b=id==2?2:4;
        for(auto r:a)for(auto be:u){
            R H=r.w*be.w;
            vec O=node(id,0,0,be.x,r.x);
            std::vector<vec> A,B;
            for(int j=0;j<16;j++)corner[j]+=H*O[j]/(4*b);
            for(auto p:g){
                A.push_back(node(id,p.x,0,be.x,r.x));
                B.push_back(node(id,0,p.x,be.x,r.x));
                R dx=-4*logl(p.x),dy=-b*logl(p.x);
                for(int k=0;k<16;k+=4){
                    for(int j=0;j<3;++j){
                        R ax=0,ay=0,px=1,py=1;
                        for(int m=0;m<=j;m++){
                            ax+=px*(A.back()[k+j-m]-O[k+j-m]);ay+=py*(B.back()[k+j-m]-O[k+j-m]);
                            px*=dx/(m+1);py*=dy/(m+1);
                        }
                        edgeX[k+1+j]-=H*p.w/p.x*ax/b;
                        edgeY[k+1+j]-=H*p.w/p.x*ay/4;
                    }
                }
            }
            for(int i=0;i<n;++i)for(int j=0;j<n;++j){
                auto x=g[i],y=g[j];vec P=node(id,x.x,y.x,be.x,r.x);
                R h=H*x.w*y.w/(x.x*y.x),f=-4*logl(x.x)-b*logl(y.x);
                for(int k=0;k<16;k+=4){
                    R e=P[k]-A[i][k]-B[j][k]+O[k];
                    bulk[k+2]+=h*e;bulk[k+3]+=h*(P[k+1]-A[i][k+1]-B[j][k+1]+O[k+1]+f*e);
                }
            }
        }
    }
    for(auto v:{corner,edgeX,edgeY,bulk}){for(R t:v)printf(" %.18Lg",t);puts("");}
}
int main(int argc,char**argv){
    if(argc==1){
        int id;R z,x,y,b,r;
        while(scanf("%d%Lf%Lf%Lf%Lf%Lf",&id,&z,&x,&y,&b,&r)==6){
            Chart w(z);w.prepare(id,x,y,b,r);
            for(auto v:w.s)printf(" %.19Lg",R(v));
            for(auto v:w.raw())printf(" %.19Lg",R(v));
            printf(" %.19Lg %.19Lg\n",R(w.W),R(w.L));
        }
        return 0;
    }
    quadrature(strtold(argv[1],nullptr),atoi(argv[2]),argc>3?atoi(argv[3]):-3,argc>4?atoi(argv[4]):4);
}
