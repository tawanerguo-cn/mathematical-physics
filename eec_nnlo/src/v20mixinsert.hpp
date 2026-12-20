// Insert this part in v20purefour.cpp after exp4, with GF as in that chart.
struct Branch {
    T a,b,c,g[2],s2[2],s3[2],s4[2];
    Branch(T a,T b,T c):a(a),b(b),c(c){
        const T R=a+b+c;
        const T Z=1.6449340668482264365L,V=1.2020569031595942854L,P=1.0823232337111381915L;
        g[0]=1/(a*(b+c));g[1]=c/(R*b*(b+c));
        auto cu=[](T x){return x*x*x;};
        s2[0]=Z/2*(a*a+sq(b+c));s2[1]=Z/2*R*R;
        s3[0]=-V/3*(cu(a)+cu(b+c));s3[1]=-V/3*(cu(R)-6*b*c*(b+c));
        s4[0]=P/4*(sq(sq(a))+sq(sq(b+c)))+sq(s2[0])/2;
        s4[1]=P/4*sq(sq(R))+sq(s2[1])/2;
    }
    S exp(int w,T L,T L3,T L4,T L31)const {
        S v=exp4(L);
        v[4]+=s4[w]+L*s3[w]+v[2]*s2[w];
        v[3]+=s3[w]+L*s2[w];v[2]+=s2[w];
        if(L3!=0){
            const T f=w?((a+b+c)*b*b):(a*c*c);
            v[3]+=f*L3;
            v[4]+=f*(L3*L+(a+b-c)*L31+(w?-2:1)*(b+c)*L4);
        }
        for(auto&x:v)x*=g[w];
        return v;
    }
};
using Poly=std::array<T,61>;
inline void hpl(T r,T&u,T&v,T&w) {
    // TABLE
    T x=r/(1+r);u=v=w=0;
    for(int j=60;j>0;j--){u=(u+A[j])*x;v=(v+B[j])*x;w=(w+C[j])*x;}
}
struct Edge {
    int x,y,p;
    Edge(int i,int coll,int chart,bool ext){
        int a=!ext&&(i==1||i==3||i==5)?2:0,b=i==coll?2:0,c=i==0||i==3||i==4;
        if(chart==0){x=ext?0:a+2*c;y=b+2*c;p=c;}
        else if(chart==1){x=a+2*c;y=b;p=b+2*c;}
        else{x=a;y=b;p=(ext?b:a)+2*c;}
    }
};
inline S regular(const Node4& K,T q){
    const int n=int(2*std::abs(q));
    if(n>mxrate)std::abort();
    S r=K.reg[n];T k=q<0?-.5:.5;
    for(int j=1;j<5;j++){r[j]*=k;k*=q<0?-.5:.5;}
    return r;
}

struct Cache {
    S wt[6];T shift[6];
    bool swap[3];
    int num;
};
template<bool init>
inline void sample(const T*l,const int*o,int coll,int at,bool xp,bool yp,int chart,bool ext,
            const Node4&X,const Node4&Y,const Node4&K,T factor,Vec&out,Cache&cache) {
    const int H=o[0],A=o[1+at],B=o[3+at],C=o[2-at],D=o[4-at];
    const T L=init?0:l[C]+l[D]-2*l[H]+(l[A]+l[B])/2;
    static const Branch F(.5,1,.5),G(1,.5,.5),Q(.5,.5,1);
    const int h=2-int(xp)-int(yp);
#ifdef V20MIX_ASYM
    if constexpr(init){
        auto rate=[&](int axis){
            auto e=[&](int i){Edge v(i,coll,chart,ext);return axis==0?v.x:axis==1?v.y:v.p;};
            return e(C)+e(D)+2*(e(A)+e(B))-3*e(H);
        };
        int x=rate(0),y=rate(1),p=rate(2);
        if((xp&&x<=0)||(yp&&y<=0))std::abort();
        cache.shift[0]=x*X.logt+y*Y.logt+p*K.logt;
        cache.wt[0]=mul(mul(weight(K,p,false),weight(X,x,xp)),weight(Y,y,yp));
    }else{
        S w=mul(cache.wt[0],exp4(l[C]+l[D]+2*(l[A]+l[B])-3*l[H]-cache.shift[0]));
        for(int j=h;j<5;j++)out[j]+=w[j-h]*factor;
    }
    return;
#endif
    const int nface=cache.num;
    int index=0;
    auto dipole=[&](int i,int m,int n,bool ab) {
#ifdef V20MIX_ORDERED
        // Keep a single analytic continuation on each chart. The two pole
        // axes never order m,n oppositely. Ordinary axes come afterwards.
        if constexpr(init){
            Edge a(m,coll,chart,ext),b(n,coll,chart,ext);
            int x=a.x-b.x,y=a.y-b.y,r=a.p-b.p;
            if(xp&&yp&&x*y<0)std::abort();
            int dir=xp&&x?x:yp&&y?y:x?x:y?y:r;
            cache.swap[index/2]=dir<0;
        }
        const bool swap=cache.swap[index/2];
#else
        const bool swap=!init&&l[m]>l[n];
#endif
        const Branch&p=ab?Q:(swap?G:F);
        int M=swap?n:m,N=swap?m:n;
        const T logq=init?0:l[M]-l[N],k=init?0:L+(2-p.c)*l[i]+p.c*l[N];
        T r=0,t=0,u=0;
        if(!init&&nface){
            hpl(std::exp(-std::abs(logq)),r,t,u);
            if(logq>0){
                const T Z=1.6449340668482264365L,V=1.2020569031595942854L,P=1.0823232337111381915L;
                u+=sq(sq(logq))/24-logq*r-2*t-7*P/4+V*logq;
                r-=logq*(sq(logq)/6+Z);
                t=-t-sq(sq(logq))/24-Z*sq(logq)/2-7*P/4;
            }
        }
        for(int w=0;w<=1;w++){
            int idx=index++;
            if constexpr(init) {
            auto power=[&](int q){
                auto d=[&](int j)->int{Edge e(j,coll,chart,ext);return q==0?e.x:q==1?e.y:e.p;};
#ifdef V20MIX_ORDERED
                return d(C)+d(D)-2*d(H)+(d(A)+d(B))/2.0+(2-p.c)*d(i)+p.c*d(N)
                       +w*(d(M)-d(N))*(p.b+p.c);
#else
                int mn=std::min(d(M),d(N)),mx=std::max(d(M),d(N));
                T b=d(C)+d(D)-2*d(H)+(d(A)+d(B))/2.0+(2-p.c)*d(i)+p.c*mn;
                // The second rate depends on which of the two coordinates
                // vanishes faster, independent of the finite value ordering.
                const T bb=ab?.5:(d(m)>d(n)?1:.5);
                return b+w*(mx-mn)*(bb+p.c);
#endif
            };
            T x=power(0),y=power(1),d=power(2);
            if((xp&&x<=0)||(yp&&y<=0))std::abort();
            cache.shift[idx]=x*X.logt+y*Y.logt+d*K.logt;
            cache.wt[idx]=mul(mul(regular(K,d),xp?weight(X,int(x),true):regular(X,x)),
                    yp?weight(Y,int(y),true):regular(Y,y));
            }else{
                const T ll=k+(w?(p.b+p.c)*logq:0)-cache.shift[idx];
                auto &b=cache.wt[idx];T f=ab?-factor:factor;
                if(!nface){
                    int d=2-h;
                    f*=p.g[w];
                    out[2]+=f*b[d];out[3]+=f*(b[d+1]+b[d]*ll);
                    out[4]+=f*(b[d+2]+b[d+1]*ll+b[d]*(ll*ll/2+p.s2[w]));
                }else{
                    S z=mul(p.exp(w,ll,r,t,u),b);
                    for(int j=h;j<5;j++)out[j]+=z[j-h]*f;
                }
            }
        }
    };
    dipole(A,B,H,false);dipole(B,A,H,false);dipole(H,B,A,true);
}
