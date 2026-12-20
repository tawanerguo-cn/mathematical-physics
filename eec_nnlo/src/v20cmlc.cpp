// C moments of a fixed ordered chain. The projected three-column measure
// carries the symmetric C_T Gram numerator, with no EEC delta or reference.
#include "v20np5fa_real.cpp"
#include <vector>
namespace cmlc {
using namespace fareal;
using L=long double;
const T zeta2=T(1.64493406684822643647L);
struct Gauss {double x,w;};
struct Node {T x; L w;};
struct Series {
    L v[5]={};
    void add(L w,L l,int index=0){
        for(int j=index;j<5;j++){v[j]+=w;w*=l/(j-index+1);}
    }
    Series operator*(const Series&b)const{
        Series r;
        for(int j=0;j<5;j++)for(int i=0;i<=j;i++)r.v[j]+=v[i]*b.v[j-i];
        return r;
    }
};
struct Mellin {
    Node node;
    Series w[5];
    Mellin(T x,L q):node{x,q}{for(auto&v:w)v.v[1]=q;}
};
std::vector<Mellin> axis(const Gauss *rule,int n,bool energy,T tiny,int mode){
    std::vector<Mellin> g;
    for(int j=0;j<n;j++){
        T t=rule[j].x,v=1-t;
        int d=(mode&1)?5:4;
        T x=std::pow(t,d),f=d/t;
        if((mode&4)&&energy || ((mode&8)&&!energy)){
            T y=pi*t/2;
            x=std::pow(std::sin(y),d);f=d*pi/(2*std::tan(y));
        }else if(energy){
            T y=v*v;
            x=x/(x+y);
            f=(1-x)*(f+2/v);
        }
        g.emplace_back(x,f*rule[j].w);
    }
    g.emplace_back(tiny,0);
    for(int a=1;a<=4;a++){
        auto&r=g[n].w[a];r.v[0]=1.L/a;
        for(int j=0;j<n;j++)r.add(-g[j].node.w,a*log(g[j].node.x),1);
    }
    return g;
}
inline T pow2(T a){return a*a;}
void all4(int nh,const Gauss*h,int nr,const Gauss*u,int na,const Gauss*v,T tiny,int mode,L S[8][4][5]){
    auto R=axis(u,nr,true,tiny,mode),X=axis(u,nr,false,tiny,mode);
    std::vector<Node> az;
    for(int j=0;j<na;j++){
        T t=v[j].x,theta=pi*t*t;
        az.push_back({std::cos(theta),2*t*v[j].w});
    }
    // Reflection covers the two other choices of the free column.
    constexpr int flip[]={0,2,1,3,7,6,5,4};
    constexpr int ord[6][3]={{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}};
    for(int f=0;f<2;f++)for(int side:{1,3}){
        int l=(f+side)%4,r=(f+4-side)%4,d=(f+2)%4;
        bool soft=f==1,coll=abs(l-f)==1;
        int rate[2][8]{};
        for(int i=0;i<8;i++){
            int a=i==1?0:i==2?2:1;
            rate[0][i]=soft?2+(i<4?(i&& (a==f||a+1==f)):2*(f==i-4)):0;
            rate[1][i]=coll?1+(i<4?(i&&a==std::min(l,f)):(i-4==l||i-4==f)):0;
        }
        for(int ix=0;ix<=nr;ix++){
            if(ix==nr&&!coll)continue;
            T x=X[ix].node.x,z=sqrt(x);
            for(int ir=0;ir<=nr;ir++){
                if(ir==nr&&!soft)continue;
                T rho=R[ir].node.x,t=rho/(1-rho);
                int face=int(ix==nr)+2*int(ir==nr);
                Series coeff[8];T rem[8];
                for(int k=0;k<8;k++){
                    int a=rate[0][k],b=rate[1][k];
                    coeff[k]=R[ir].w[a]*X[ix].w[b];
                    rem[k]=log(tiny)*(a*int(ir==nr)+b*int(ix==nr));
                }
                for(auto az0:az){
                    T c=az0.x,dx=x-2*z*c,dist=1+dx,gram=x*(1-c*c);
                    T B=log(dist)-log1p(x)+zeta2*x/pow2(1+x);
                    for(int ia=0;ia<nh;ia++)for(int ib=0;ib<nh;ib++){
                        int power=(mode&2)?4:3;
                        T a=h[ia].x,b=h[ib].x;
                        T eu=power==3?a*a*a:pow2(a*a),ev=power==3?b*b*b:pow2(b*b);
                        T E[]={1,eu,eu*ev};
                        T H0=E[1]+E[2]+E[1]*E[2],H=H0/(1-rho);
                        L w=h[ia].w*h[ib].w*power*power/(a*b)*az0.w/(1-rho);
                        for(auto p:ord){
                            T el=E[p[0]],er=E[p[1]],ed=E[p[2]];
                            T df=el*x+er+ed*dist;
                            T ef=H0*t/df;
                            T Cw=6*el*er*ed/((er+ed+ef*x)*(el+ed+ef)*(el+er+ef*dist))*(1+ef*gram/(2*df));
                            T s[4][4]={};
                            s[l][r]=s[r][l]=el*er;s[l][d]=s[d][l]=el*ed;s[r][d]=s[d][r]=er*ed;
                            s[f][l]=s[l][f]=ef*el*x;s[f][r]=s[r][f]=ef*er;s[f][d]=s[d][f]=ef*ed*dist;
                            // Opposite pair products are proportional to x,1,dist.
                            // Products corresponding to the two diagonals always carry dist.
                            T W=(f==0?l==1:l==0)?x:1;
                            T Z=ef*el*er*ed*(W==1?-dx:x-dist);
                            T amp=n4(s[0][3],s[0][1],s[0][2],s[3][1],s[3][2],s[1][2],Z);
                            L val=w*Cw*(s[0][3]/H)*(amp/H/H);
                            T q[4];for(int p=0;p<4;p++)q[p]=log(s[p][(p+1)%4]/H);
                            T diag[]={log(s[0][2]/H),log(s[1][3]/H)};
                            T phi=q[0]+q[1]+q[2]-q[3];
                            T insert[8]={0,q[0],q[2],q[1]};
                            for(int j=0;j<4;j++)
                                insert[j+4]=q[(j+3)%4]+q[j]-diag[1-j%2]+((j+f)%2?B:0);
                            if(!face){
                                const L u=val*coeff[0].v[2]; // both logarithmic differences
                                for(int i=0;i<8;i++){
                                    L ex=phi+insert[i];auto&row=S[i][0];
                                    row[2]+=u;row[3]+=u*ex;row[4]+=u*ex*ex/2;
                                }
                            }else for(int i=0;i<8;i++){
                                L ex=phi+insert[i]-rem[i],e=val;
                                int j0=face==3?0:1;
                                for(int k=0;k<=4-j0;k++){
                                    for(int j=j0;j+k<5;j++)S[i][face][j+k]+=coeff[i].v[j]*e;
                                    e*=ex/(k+1);
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    for(int i=0;i<8;i++)if(i<=flip[i])for(int j=0;j<4;j++)for(int k=0;k<5;k++){
        S[i][j][k]+=S[flip[i]][j][k];
        S[flip[i]][j][k]=S[i][j][k];
    }
}
API void cfour(int nh,const Gauss*h,int nr,const Gauss*u,int na,const Gauss*v,double tiny,int mode,double*out){
    L y[8][4][5]={};
    all4(nh,h,nr,u,na,v,tiny,mode,y);
    int n=0;for(auto&a:y)for(auto&b:a)for(auto x:b)out[n++]=x;
}
}

namespace cmlc {
inline Res eval5(const Chart&ch,const T*vars,T em,T en,const Az&ang,int mode,T*trace=nullptr){
    T r=vars[0],s=vars[1],x=vars[2],y=vars[3];
    if(!ch.type){if(ch.split==1)x*=y;if(ch.split==2)y*=x;}
    else{s*=r;if(ch.energy)std::swap(r,s);}
    Point h{};
    h.angular(ch,x,y,ang,true);
    const int m=ch.m,n=ch.n,k=ch.k,i=ch.i,j=ch.j;
    T*E=h.E;
    E[m]=em;E[n]=en;E[k]=1;
    const T H0=em*en+em+en;
    auto D0=[&](int l){return em*h.a(l,m)+en*h.a(l,n)+h.a(l,k);};
    T di=D0(i),dj=D0(j);
    T jac=1;
    auto insert=[&](T u,T d){
        T sc=H0/d;
        if(mode&1)sc=sqrt(sc);
        if(mode&2)sc=1;
        if(mode&64)return (H0/(em+en+1))*u/(1-u);
        if(mode&8){
            T base=H0/(em+en+1),l=(1-u)*base+u*sc;
            jac*=((1-u)*(1-u)*base+u*(2-u)*sc)/l;
            return u*l/(1-u);
        }
        if(mode&4){
            T base=H0/(em+en+1),w=base/sc,l=1-u+u*w;
            jac*=((1-u)*(1+u)+u*u*w)/l;
            return base*u/((1-u)*l);
        }
        return sc*u/(1-u);
    };
    E[i]=insert(r,di);E[j]=insert(s,dj);
    T H=H0+di*E[i]+dj*E[j]+h.s(i,j);
    auto extra=[&](int a){return E[i]*h.a(a,i)+E[j]*h.a(a,j);};
    auto det=[&](int a,int b,T d){
        T v=h.p[a].i*h.q[a].r-h.p[a].r*h.q[a].i;
        return E[a]*v*v/(d+E[b]*h.a(a,b));
    };
    T num=6*em*en/((en+1+extra(m))*(em+1+extra(n))*(em+en+extra(k)));
    T measure=num*(1+(det(i,j,di)+det(j,i,dj))/2);
    T a=h.s(0,4);
    T ln=log(h.s(0,1))+log(h.s(1,2))+log(h.s(2,3))+log(h.s(3,4))-log(a)-3*log(H);
    T amp;
    int flag=(mode>>8)&15;
    bool left=!(flag&1),right=!(flag&2);
    if(ch.type){right=right||left;if(ch.energy)std::swap(left,right);}
    if(!(mode&16)&&(left||right))amp=left&&right?both(h,ch):single(h,left?i:j);
    else{Engine g(h.p,h.q,h.d,E);amp=g.value();}
    if(trace){
        int a1=0;
        for(int a=0;a<5;a++)for(int b=a+1;b<5;b++)trace[a1++]=h.s(a,b)/H;
        trace[10]=num;trace[11]=measure;trace[12]=amp/H/H;
    }
    return {jac*measure*ch.ref*(a/H)*(amp/H/H)/((1-r)*(1-s)),ln};
}
API void ctrace(const Chart*ch,const double*x,double*out){
    T v[]={T(x[0]),T(x[1]),T(x[2]),T(x[3])};
    T tr[13];
    auto q=eval5(*ch,v,x[4],x[5],Az(0,x[6],x[7]),15<<8,tr);
    for(int j=0;j<13;j++)out[j]=tr[j];
    out[13]=q.val;out[14]=q.ln;
}
API void cbulk(const Chart*charts,int m,int n,const double*x,double*out,
               double tiny,double pr,double px,double tail,int mode){
    T logtiny=log(T(tiny));
    for(int i=0;i<n;i++,x+=8,out+=80){
        T r[4],lr[4],fac[4];
        for(int j=0;j<4;j++){
            T v=x[j],power=j<2?pr:px;
            r[j]=std::pow(v,power);fac[j]=power/v;
            if(j<2){
                T w=1-v,h=r[j]+std::pow(w,T(tail));
                r[j]/=h;fac[j]=(1-r[j])*(power/v+tail/w);
            }
            lr[j]=log(r[j]);
        }
        T u=x[4],v=x[5];
        T em=pow2(u/(1-u)),en=pow2(v/(1-v));
        T hard=4/(u*(1-u)*v*(1-v));
        const Az a(0,x[6],x[7]);
        L ans[80]={};
        for(int k=0;k<m;k++){
            const auto& ch=charts[k];int mask=ch.active;
            for(int f=mask;;f=(f-1)&mask){
                int flag=f|(15^mask);
                T val[4],extra=0;
                for(int l=0;l<4;l++){
                    bool use=flag>>l&1;
                    val[l]=use?r[l]:T(tiny);
                    if(!use)extra-=ch.rate[l]*logtiny;
                }
                const auto p=eval5(ch,val,em,en,a,mode|(flag<<8));
                for(int b=flag;b<16;b=(b+1)|flag){
                    if(b<12&&(b<4||(b&12)!=(flag&12)))continue;
                    if((mode&32)&&!(b&1)&&(ch.type||!(b&2)))continue;
                    L h=p.val*hard,U=p.ln+extra;
                    for(int l=0;l<4;l++){
                        if(b>>l&1){
                            h*=fac[l];
                            if(!(flag>>l&1))U+=ch.rate[l]*lr[l];
                        }else h/=ch.rate[l];
                    }
                    if(__builtin_parity(unsigned(flag^b)))h=-h;
                    int j=__builtin_popcount(unsigned(b)),o=5*b;
                    if(b<12){
                        const L q=cap(7168,ch,b,r,a);
                        h*=-q;
                        ans[o+j+1]+=h;
                        if(j<3)ans[o+j+2]+=h*(U+q/2);
                        if(j<2)ans[o+j+3]+=h*(U*(U+q)/2+q*q/6);
                        continue;
                    }
                    for(int q=j;q<=4;q++){ans[o+q]+=h;h*=U/(q-j+1);}
                }
                if(!f)break;
            }
        }
        for(int j=0;j<80;j++)out[j]=ans[j];
    }
}
}

