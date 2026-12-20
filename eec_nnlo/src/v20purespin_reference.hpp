#ifndef V20PURESPIN_REFERENCE_HPP
#define V20PURESPIN_REFERENCE_HPP
#include "v20purespin.hpp"
#include <initializer_list>
// Direct subset recursion. Only used to check the fast closed formula.
namespace purespin {
namespace detail {
template<class T> struct Spin {C<T> x,y;};
template<class T> struct Chart {
    using Z=C<T>;using V=Spin<T>;
    T A,B,U[8]{},W[8]{},d[8]{},a[8]{},b[8]{};
    Z z[8];
    Chart(T A,T B,const T u[3],const T v[3],const T c[3],const T s[3]):A(A),B(B) {
        using std::sqrt;
        T ur[3],vr[3]; Z phi[3];
        for(int i=0;i<3;i++){
            const int k=1<<i;
            ur[i]=sqrt(u[i]);vr[i]=sqrt(v[i]);phi[i]=Z(c[i],s[i]);
            U[k]=u[i]; W[k]=v[i];z[k]=phi[i]*(ur[i]*vr[i]);
        }
        for(int i=0;i<3;i++)for(int j=0;j<i;j++){
            const int k=(1<<i)+(1<<j);
            d[k]=(phi[j]*(ur[i]*vr[j])-phi[i]*(ur[j]*vr[i])).sq();
            d[7]+=d[k];
        }
        for(int k:{3,5,6,7}){
            const int i=k&-k,j=k-i;
            U[k]=U[i]+U[j];W[k]=W[i]+W[j];z[k]=z[i]+z[j];
            a[k]=1/(A*W[k]+d[k]);b[k]=1/(B*U[k]+d[k]);
        }
    }
    inline T helicity(int minus) const {
        V L[8]{},R[8]{};
        L[0].y=Z(1);R[0].x=Z(1);
        for(int i=1;i<8;i<<=1){
            if(i&minus)L[i]={-z[i]*(1/A),Z(1+U[i]/A)};
            else R[i]={Z(-1-W[i]/B),z[i]*(1/B)};
        }
        for(int k:{3,5,6,7}){
            Z lx,ly,rx,ry;
            for(int t=k;t;t&=t-1){
                const int i=t&-t, j=k-i;
                if(i&minus){
                    ly+=L[j].x*z[i].cc()+L[j].y*W[i];
                    rx+=R[j].y*z[i].cc();ry+=R[j].y*W[i];
                }else{
                    lx+=L[j].x*U[i];ly+=L[j].x*z[i].cc();
                    rx+=R[j].x*U[i]+R[j].y*z[i].cc();
                }
            }
            L[k]={(lx*W[k]-ly*z[k])*a[k],(ly*(A+U[k])-lx*z[k].cc())*a[k]};
            R[k]={(z[k].cc()*ry-rx*(B+W[k]))*b[k],(z[k]*rx-ry*U[k])*b[k]};
        }
        Z xx,xy,yx,yy;
        for(int i=0;i<8;i++){
            const V l=L[i],r=R[7-i];
            xx+=l.x*r.x;xy+=l.x*r.y;yx+=l.y*r.x;yy+=l.y*r.y;
        }
        return xy.sq()+yx.sq()-2*(xx.r*yy.r+xx.i*yy.i);
    }
};
}
template<class T> inline T recursive(T A,T B,const T u[3],const T v[3],const T c[3],const T s[3]){
    const detail::Chart<T> f(A,B,u,v,c,s);
    T ans=0;
    for(int h=0;h<8;h++)ans+=f.helicity(h);
    const T t=A*B;
    return ans*(t*t*t/6);
}
}
#endif
