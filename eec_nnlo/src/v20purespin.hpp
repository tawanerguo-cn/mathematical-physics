#ifndef V20PURESPIN_HPP
#define V20PURESPIN_HPP
#include <cmath>
// q=(sqrt(A),0), qbar=(0,sqrt(B)), g_i=(sqrt(u_i),sqrt(v_i)*exp(i phi_i)).
// tree = (AB)^2 prod_i(u_i v_i) H_4 / 192. No Q^2 factor or measurement.
namespace purespin {
namespace detail {
template<class T> struct C {
    T r,i;
    C():r(0),i(0){}
    C(T a,T b=0):r(a),i(b){}
    inline C operator+(C z)const{return C(r+z.r,i+z.i);}
    inline C operator-(C z)const{return C(r-z.r,i-z.i);}
    inline C operator-()const{return C(-r,-i);}
    inline C operator*(C z)const{return C(r*z.r-i*z.i,r*z.i+i*z.r);}
    inline C operator*(T k)const{return C(r*k,i*k);}
    inline C cc()const{return C(r,-i);}
    inline T sq()const{return r*r+i*i;}
    inline void operator+=(C z){r+=z.r;i+=z.i;}
};
template<class T> struct Fast {
    using Z=C<T>;
    // Pair[i][k] holds (Lx,Ly,Rx,Ry) for i+,k-. The currents already
    // carry the factors A and B and all external sqrt(u v) factors.
    struct Pair {Z x,y,r,t;};
    Z z[3],total;
    T A,B,U,V,DA,DB,H;
    Pair pairs[3][3];

    Fast(T a,T b,const T u[3],const T v[3],const T c[3],const T s[3]):A(a),B(b) {
        using std::sqrt;
        T ur[3],vr[3]; Z phi[3];
        U=(u[0]+u[1])+u[2]; V=(v[0]+v[1])+v[2];
        for(int i=0;i<3;i++){
            ur[i]=sqrt(u[i]);vr[i]=sqrt(v[i]);phi[i]=Z(c[i],s[i]);
            z[i]=phi[i]*(ur[i]*vr[i]);total+=z[i];
        }
        T sum=T(0);
        for(int i=0;i<3;i++)for(int k=0;k<i;k++){
            Z p=phi[k]*(ur[i]*vr[k]),q=phi[i]*(ur[k]*vr[i]);
            Z delta=(p-q).cc(),f=p*delta,g=-q*delta,r=z[i].cc()*z[k];
            T d=delta.sq();
            sum+=d;
            T l=1/(A*(v[i]+v[k])+d),h=1/(B*(u[i]+u[k])+d);
            pairs[i][k]={-(f*z[k])*l,(f*u[k]-r*A)*l,(f*v[i]-r*B).cc()*h,-(f.cc()*z[i])*h};
            pairs[k][i]={-(g*z[i])*l,(g*u[i]-r.cc()*A)*l,(g*v[k]-r.cc()*B).cc()*h,-(g.cc()*z[k])*h};
        }
        DA=1/(A*V+sum); DB=1/(B*U+sum); H=A*(B+V)+B*U+sum;
    }
    inline T mixed(int k,int i,int j,T a,T b,T av,T bv,T da,T db,
                   const T* u,const T* v,Pair m,Pair n)const {
        const Z zz=z[i]+z[j],cc=total.cc(),g=z[k];
        const T bl=b+v[i],br=b+v[j],al=a+u[k];
        const Z p=m.x*u[j]+n.x*u[i],q=m.x*z[j].cc()+n.x*z[i].cc();
        const Z r=m.r*u[j]+n.r*u[i]+m.t*z[j].cc()+n.t*z[i].cc()-g.cc()*zz;
        const Z s=-zz*v[k];
        const Z xx=(p*bv-q*total)*(b*da)-g*(bl+v[j])-m.x*br-n.x*bl;
        const Z xy=g*zz+m.x*z[j]+n.x*z[i];
        const Z yx=(q*(a+av)-p*cc)*(b*da)+(s*cc-r*(b+bv))*(a*db)
                     +Z(al*(bl+v[j]))-m.y*br-n.y*bl;
        const Z t=xx*(1/(b+bv));
        // Current conservation removes yy. This form is a sum of squares
        // even with nonzero transverse recoil. H is Q^2 in this chart.
        return (xy+t*total).sq()+(yx+t*cc).sq()+2*H*t.sq();
    }
    static inline Pair reverse(const Pair &m){return {m.t,m.r,m.y,m.x};}
    inline T value(const T* u,const T* v)const {
        // All plus and all minus. Each mixed pair is recycled under
        // exchange of the fermion endpoints and reversal of the line.
        T x=A*(B+V),y=B*(A+U),ans=x*x+y*y;
        for(int k=0;k<3;k++){
            const int i=(k+1)%3,j=3-i-k;
            ans+=mixed(k,i,j,A,B,U,V,DA,DB,u,v,pairs[i][k],pairs[j][k]);
            ans+=mixed(k,i,j,B,A,V,U,DB,DA,v,u,reverse(pairs[k][i]),reverse(pairs[k][j]));
        }
        return ans*(A*B/6);
    }
};
}
template<class T> inline T tree(T A,T B,const T u[3],const T v[3],const T c[3],const T s[3]){
    return detail::Fast<T>(A,B,u,v,c,s).value(u,v);
}
}
#endif
