#ifndef V20MIXSPIN_HPP
#define V20MIXSPIN_HPP
#include "v20purespin.hpp"
// Leg 0 is the photon. Legs 1,2 are the ordered colored pair.
// Output: (AB)^2 u0 v0 sqrt(u1 v1 u2 v2) s12 * (-3 Re sum M12 M21*)/192.
namespace mixspin {
namespace detail {
template<class T> using Z=purespin::detail::C<T>;
template<class T> struct Spin {
    Z<T> x,y;
    inline Spin operator+(const Spin& q)const{return {x+q.x,y+q.y};}
    inline Spin operator*(const Z<T>& g)const{return {x*g,y*g};}
};
template<class T> struct M {
    using C=Z<T>;using V=Spin<T>;
    C a,b,c,d;
    inline V left(const V& x)const{return {x.x*a+x.y*c,x.x*b+x.y*d};}
    inline V right(const V& y)const{return {a*y.x+b*y.y,c*y.x+d*y.y};}
    inline M operator*(const C& g)const{return {a*g,b*g,c*g,d*g};}
    inline M operator+(const M& q)const{return {a+q.a,b+q.b,c+q.c,d+q.d};}
};
template<class T> struct Den {
    using C=Z<T>;using V=Spin<T>;
    T a,b,u,v;C z;
    Den()=default;
    Den(T A,T B,T U,T W,const C& Z0,T mass):a(1/(A*W+mass)),b(-1/(B*U+mass)),u(U),v(W),z(Z0){}
    inline V left(const V& p,T A)const{
        return {(p.x*v-p.y*z)*a,(p.y*(A+u)-p.x*z.cc())*a};
    }
    inline V right(const V& p,T B)const{
        return {(p.x*(B+v)-p.y*z.cc())*b,(p.y*u-p.x*z)*b};
    }
};
template<class T> struct Current {
    using C=Z<T>;using V=Spin<T>;
    C xx,xy,yx,yy;
    inline void add(const V& l,const V& r){
        xx+=l.x*r.x;xy+=l.x*r.y;yx+=l.y*r.x;yy+=l.y*r.y;
    }
    inline void transverse(const C& z,T w,bool first){
        xx=(first?xx:yy)*w;
        xy+=xx*z;yx+=xx*z.cc();
    }
};
template<class T> inline T dot(const Z<T>& x,const Z<T>& y){return x.r*y.r+x.i*y.i;}
// Pass complex arguments by reference to avoid aligned AVX stack copies on MinGW.
template<class T> struct Kernel {
    using C=Z<T>;using V=Spin<T>;using Mat=M<T>;using J=Current<T>;
    T A,B,h,w,U,V0;
    C zt,delta,rho;
    bool first;
    T a[3],b[3];
    C p[3],q[3],z[3];
    Mat photon[2],left[3][2],right[3][2];
    V L[3][2],R[3][2],LP[3][2][2],RP[3][2][2];
    Den<T> pair,all;
    static inline C phase2(const C& d){
        const T re=d.r,im=d.i;
        if((re>T(0)?re:-re)>(im>T(0)?im:-im)){
            T k=im/re;
            return C(1-k*k,2*k)*(T(1)/(1+k*k));
        }
        T k=re/im;
        return C(k*k-1,2*k)*(T(1)/(1+k*k));
    }
    Kernel(T A0,T B0,const T u[3],const T v[3],const T c[3],const T s[3],int supplied,const C& d):A(A0),B(B0){
        using std::sqrt;
        for(int i=0;i<3;i++){
            a[i]=sqrt(u[i]);b[i]=sqrt(v[i]);p[i]=C(c[i],s[i]);
            q[i]=p[i]*b[i];z[i]=q[i]*a[i];
        }
        delta=supplied==2?C():supplied?d:q[2]*a[1]-q[1]*a[2];
        const T mass=delta.sq();
        rho=phase2(supplied==2?d:delta);
        const T U12=u[1]+u[2],V12=v[1]+v[2];
        const C Z12=z[1]+z[2];
        pair=Den<T>(A,B,U12,V12,Z12,mass);
        U=U12+u[0];V0=V12+v[0];zt=Z12+z[0];
        photon[0]={C(u[0]),z[0].cc(),C(),C()};
        photon[1]={C(),z[0].cc(),C(),C(v[0])};
        L[0][1]={-z[0],C(A+u[0])};
        R[0][0]={C(-B-v[0]),z[0]};
        T sum=mass;
        for(int i=1;i<3;i++){
            left[i][0]={C(a[i]),q[i].cc(),C(),C()};
            left[i][1]={C(-a[i]),C(),-q[i],C()};
            right[i][0]={C(),C(),-p[i]*a[i],C(-b[i])};
            right[i][1]={C(),p[i].cc()*a[i],C(),C(b[i])};
            L[i][1]={-q[i],C(a[i])};
            R[i][0]={C(-b[i]),p[i]*a[i]};
            const C e=q[0]*a[i]-q[i]*a[0];
            const T edge=e.sq();
            sum+=edge;
            // Contract the collinear propagator analytically. In particular
            // the rank-one matrix of the adjacent gluon kills its own spinor.
            const T ia=-1/(A*(v[i]+v[0])+edge),ib=-1/(B*(u[i]+u[0])+edge);
            LP[i][1][1]=L[i][1];
            LP[i][0][1]=V{q[0]*e.cc(),q[i].cc()*A-e.cc()*a[0]}*(z[0]*ia);
            LP[i][1][0]=V{-q[i]*e.cc(),e.cc()*a[i]+q[0].cc()*A}*(q[i]*(a[0]*ia));
            RP[i][0][0]={C(b[i]),-p[i]*a[i]};
            RP[i][1][0]=V{C(B*a[i])+q[0].cc()*e,-e*a[0]}*(p[i].cc()*z[0]*ib);
            RP[i][0][1]=V{C(B*a[0])-q[i].cc()*e,e*a[i]}*(p[i]*q[0].cc()*(a[i]*ib));
        }
        all=Den<T>(A,B,U,V0,zt,sum);
        h=A*(B+V0)+B*U+sum;
        first=(B+V0>A+U);
        w=T(1)/(first?B+V0:A+U);
    }
    // Gauge-subtract the pair momentum before dividing by conj(<ij>).
    // The ordered current carries its *own* <ij>, not a real square root.
    inline Mat projection(int i,int j)const{
        const C g=q[j]*a[i]+q[i]*a[j],t=q[i]*q[j];
        const T f=T(1)/(pair.u+pair.v);
        const C c=(g+g.cc()*rho)*(f/2);
        return {c,(t.cc()*rho-C(a[i]*a[j]))*f,(t-rho*(a[i]*a[j]))*f,-c};
    }
    inline Mat gluon(int i,int j,int m,int n,const C& d,const Mat& P)const{
        const C xy=(m!=n)?C(a[i]*b[j]):(m?-p[j].cc()*d:-p[j]*d.cc());
        const C xi=m?-(rho*q[j].cc()):q[j];
        const C xj=n?(rho*p[j].cc())*a[i]:-p[j]*a[i];
        return P*(-xy)+left[i][m]*xj+right[j][n]*(-xi);
    }
    inline void ordered(int i,int j,int m,int n,const C& d,const Mat& P,J out[2])const{
        const Mat& X=left[i][m];const Mat& Y=right[j][n];
        const Mat G=gluon(i,j,m,n,d,P);
        const V l=L[i][m]*d,r=R[j][n]*d;
        const V l2=pair.left(Y.left(l)+V{G.c*A,G.d*A},A);
        const V r2=pair.right(X.right(r)+V{G.a*B,G.c*B},B);
        for(int k=0;k<2;k++){
            const V& lp=LP[i][m][k];const V& rp=RP[j][n][k];
            const V l3=all.left(photon[k].left(l2)+Y.left(lp)*d+G.left(L[0][k]),A);
            const V r3=all.right(photon[k].right(r2)+X.right(rp)*d+G.right(R[0][k]),B);
            J f{l3.x*B,C(),l3.y*B+r3.x*A,r3.y*A};
            f.add(l,rp);f.add(lp,r);
            f.add(l2,R[0][k]);f.add(L[0][k],r2);
            f.transverse(zt,w,first);
            out[k]=f;
        }
    }
    inline T value()const{
        T total=0;
        const Mat P=projection(1,2);
        for(int m=0;m<2;m++)for(int n=0;n<2;n++){
            J f[2],g[2];
            ordered(1,2,m,n,delta,P,f);
            ordered(2,1,n,m,-delta,P,g);
            for(int k=0;k<2;k++)
                total+=dot(f[k].xy,g[k].xy)+dot(f[k].yx,g[k].yx)+2*h*dot(f[k].xx,g[k].xx);
        }
        return total*(A*B/2);
    }
};
}
template<class T> inline T tree(T A,T B,const T u[3],const T v[3],const T c[3],const T s[3]){
    return detail::Kernel<T>(A,B,u,v,c,s,false,{}).value();
}
template<class T> inline T tree(T A,T B,const T u[3],const T v[3],const T c[3],const T s[3],T re,T im){
    return detail::Kernel<T>(A,B,u,v,c,s,true,{re,im}).value();
}
// Only for s12=0 with a specified nonzero complex direction of approach.
template<class T> inline T tree_limit(T A,T B,const T u[3],const T v[3],const T c[3],const T s[3],T re,T im){
    return detail::Kernel<T>(A,B,u,v,c,s,2,{re,im}).value();
}
}
#endif
