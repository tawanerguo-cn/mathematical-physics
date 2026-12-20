// Align the angular support by a triangular spinor map preserving the t0=0 pin.
// This file is included inside namespace gg.
inline T low(T q){
    q/=1-target;
    if(q<.2L)return 1;
    if(q>.84L)return 0;
    const T t=(q-.2L)/.64L;
    return 1-t*t*(3-2*t);
}
struct Boost{
    using C=purespin::detail::C<T>;
    const Angular &a;
    T Z,M,lt,fac[2],scale;
    Boost(const Angular& a,T z):a(a),Z(z){
        M=(1-z)/(1-target);
        lt=logl(M);
        fac[0]=expm1l(a.p*lt)/z;
        fac[1]=expm1l((1-a.p)*lt)/z;
        scale=4*normal()*lt*a.dp;
    }
    inline Cell eval(T t,T U,T V,bool soft)const{
        const T c=soft?(1-U+U*U/2)*(1-V+V*V/2):low(U*V);
        if(!c)return {};
        if(soft){U=1e-235L;V=1e-235L;}
        const T k=sqrtl(U*V),E=1-U*V,r=sqrtl(E),A=1-U,B=1-V;
        const C g(a.c[0],a.s[0]),h(a.c[1],a.s[1]);
        const T a0=sqrtl(t),b0=sqrtl(1-t),a1=sqrtl(1-Z),b1=sqrtl(Z);
        const C X[2]={C(a0),C(a0*a1)-h*(b0*b1)};
        const C Y[2]={g*b0,g*(C(b0*a1)+h*(a0*b1))};
        T u[3]={0,0,U},v[3]={0,0,V},co[3]={0,0,1},si[3]={0,0,0};
        T D[2],P[2],Q[2];
        for(int i=0;i<2;i++){
            C H=Y[i]*r+X[i]*k;
            P[i]=X[i].sq();Q[i]=H.sq();D[i]=P[i]+Q[i];
            u[i]=fac[i]*P[i];v[i]=fac[i]*Q[i];
            C q=H*X[i].cc();
            const T d=sqrtl(P[i]*Q[i]);
            co[i]=q.r/d;si[i]=q.i/d;
        }
        const T H=target*M*E/Z;
        const T den=P[0]*Q[0]/sq(D[0])+P[1]*Q[1]/sq(D[1]);
        const T J=E*E/(D[0]*sq(D[1])*den);
        const T N=purespin::tree(A,B,u,v,co,si);
        const T l=logl(sq(fac[0]*fac[1])*Q[0]*P[1]*Q[1]/(H*H*H));
        return {c*scale*N*J/(A*B*H*H*H),l};
    }
};
inline V reduce(V* y,int m,T* x,T* dx,int first,T common){
    for(int j=0;j<m;j++){
        T rate=j?1:first,d=rate*logl(x[j]);
        const V h={1,d,d*d/2,d*d*d/6};
        for(int k=0;k<(1<<m);k+=2<<j){
            const V &a0=y[k],&b0=y[k+(1<<j)];
            V w{};
            for(int i=0;i<4;i++){
                w[i]=b0[i]/rate;
                for(int s=0;s<i;s++)w[i]+=dx[j]*(a0[s]-b0[s])*h[i-1-s];
            }
            y[k]=w;
        }
    }
    V out{};
    for(int k=0;k<=m;k++)out[3-m+k]=common*y[0][k];
    return out;
}
inline V boosted(const double *u,const Angular &a,int sec,T tiny,T power){
    V y[8]={};
    T x[3],dx[3];
    for(int j=0;j<3;j++){x[j]=powl(u[j],power);dx[j]=power/u[j];}
    const T t=pi*u[3];
    const T Z=target*sq(sinl(t/2));
    const Boost b(a,Z);
    for(int k=0;k<4;k++){
        if(sec==0&&(k&2)) continue;
        T m=(k&1)?tiny:x[0],q=(k&2)?tiny:x[1];
        T z=sec?m*q:m,U=sec?m:m*q;
        y[k]=series(b.eval(z,U,x[2],false));
        V soft=series(b.eval(z,U,x[2],true));
        for(int i=0;i<4;i++)y[k][i]-=soft[i];
    }
    return reduce(y,3,x,dx,2,target*pi*sinl(t)/2);
}
