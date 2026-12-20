#ifndef V20NP5FA_SPIN_HPP
#define V20NP5FA_SPIN_HPP
#include "v20purespin.hpp"
#include <algorithm>
#include <cmath>
namespace ordered5 {
template<class T>
struct Kernel {
    using C=purespin::detail::C<T>;
    struct G { C e;T l=0; };
    struct F { C a,h; };
    T W[5][5]{},S[5][5]{},D[4]{};
    C Z[5][5][5]{};
    static inline T dot(C a,C b){return a.r*b.r+a.i*b.i;}
    // Spinor columns (p_i,q_i) and signed determinants d_ij=p_i q_j - q_i p_j.
    // Supplying d_ij explicitly preserves pairs below machine angular resolution.
    Kernel(const C*p,const C*q,const C d[5][5],const T*E){
        using std::sqrt;
        T sc[5]; C first[5];
        for(int j=0;j<5;j++)sc[j]=(p[j].sq()+q[j].sq())/8;
        for(int k=0;k<6;k++){
            const T c[]={1,T(.5),-T(.5),-1,-T(.5),T(.5)};
            const T s[]={0,T(.866025403784438646763723170752936L),T(.866025403784438646763723170752936L),0,-T(.866025403784438646763723170752936L),-T(.866025403784438646763723170752936L)};
            C r(c[k],s[k]);
            bool ok=true;
            for(int j=0;j<5;j++){
                first[j]=p[j]+q[j]*r;
                if(first[j].sq()<sc[j]){ok=false;break;}
            }
            if(ok)break;
        }
        C dif[5][5];
        for(int i=0;i<5;i++){
            W[i][i]=E[i]*first[i].sq()/2;
            first[i]=first[i].cc()*(1/first[i].sq());
            for(int j=0;j<i;j++)dif[j][i]=first[i]*first[j]*d[j][i]*(-2);
        }
        for(int i=0;i<5;i++)for(int j=i+1;j<5;j++)W[i][j]=W[i][j-1]+W[j][j];
        for(int i=0;i<5;i++){
            for(int j=i+1;j<5;j++){
                T m=0;
                for(int l=i;l<j;l++)m+=E[j]*E[l]*d[l][j].sq();
                S[i][j]=S[i][j-1]+m;
                if(j==i+1)D[i]=sqrt(m);
                for(int k=i;k<j;k++){
                    C v;
                    for(int l=i;l<=k;l++)
                        for(int t=k+1;t<=j;t++)
                            v+=dif[l][t]*((W[l][l]/W[i][k])*(W[t][t]/W[k+1][j]));
                    Z[i][k][j]=v;
                }
            }
        }
    }
    // Light-cone gauge. A gluon is (0,e,2 Z.e+l) in (+,transverse,-).
    inline void branch(G& g,int i,int k,int j,const G&A,const G&B)const{
        const T a=W[i][k],b=W[k+1][j],w=a+b;
        const C d=Z[i][k][j];
        const T m=dot(A.e,B.e);
        const T x=2*b*dot(A.e,d)+(b+a/2)*A.l;
        const T y=-2*a*dot(B.e,d)+(a+b/2)*B.l;
        g.e+=(d*(2*m*a*b/w)+A.e*y-B.e*x)*(D[k]/S[i][j]);
        g.l+=-2*m*(a-b)*D[k]/(w*w);
    }
    inline void left(F& out,int k,int j,const F&A,const G&B)const{
        const T w=W[0][j],r=W[0][k]/w;
        const C d=-Z[0][k][j];
        out.a+=(A.h*B.e.cc()+A.a*(d*B.e.cc()+d.cc()*B.e*r+C(B.l)))*(D[k]*w/S[0][j]);
        out.h+=A.a*B.e*(D[k]/w);
    }
    inline void right(F& out,int i,int k,const G&A,const F&B)const{
        const T w=W[i][4],r=W[k+1][4]/w;
        const C d=Z[i][k][4];
        out.a+=(B.h*A.e+B.a*(d.cc()*A.e+d*A.e.cc()*r+C(A.l)))*(-D[k]*w/S[i][4]);
        out.h+=B.a*A.e.cc()*(-D[k]/w);
    }
    inline T finish(const F*L,const F*R)const{
        T w=1/W[0][4];
        C t,x,y;
        for(int j=0;j<4;j++){
            const auto&l=L[j];const auto&r=R[j+1];
            const auto d=Z[0][j][4];
            const C z=l.a*r.a*D[j];
            t+=z;
            x+=l.h*r.a*D[j]-z*d*(W[j+1][4]*w);
            y+=l.a*r.h*D[j]+z*d.cc()*(W[0][j]*w);
        }
        return x.sq()+y.sq()+2*S[0][4]*(t*w).sq();
    }
    // Return |A_ordered|^2/32 times s_ai s_ij s_jk s_kb.
    inline T value()const{
        using std::sqrt;
        const G E[]={{C(1),0},{C(0,1),0}};
        F L[4]{},R[5]{};
        L[0].a=C(sqrt(W[0][0]));R[4].a=C(sqrt(W[4][4]));
        T ans=0;
        for(const auto&a:E){
            L[1]={};left(L[1],0,1,L[0],a);
            for(const auto&b:E){
                G ab{};branch(ab,1,1,2,a,b);
                L[2]={};left(L[2],0,2,L[0],ab);left(L[2],1,2,L[1],b);
                for(const auto&c:E){
                    G bc{},abc{};
                    branch(bc,2,2,3,b,c);
                    branch(abc,1,1,3,a,bc);branch(abc,1,2,3,ab,c);
                    abc.e+=(b.e*(-2*dot(a.e,c.e))+c.e*dot(a.e,b.e)+a.e*dot(b.e,c.e))*(D[1]*D[2]/S[1][3]);
                    L[3]={};left(L[3],0,3,L[0],abc);left(L[3],1,3,L[1],bc);left(L[3],2,3,L[2],c);
                    R[3]={};right(R[3],3,3,c,R[4]);
                    R[2]={};right(R[2],2,3,bc,R[4]);right(R[2],2,2,b,R[3]);
                    R[1]={};right(R[1],1,3,abc,R[4]);right(R[1],1,2,ab,R[3]);right(R[1],1,1,a,R[2]);
                    ans+=finish(L,R);
                }
            }
        }
        return ans/8;
    }
};
}
#endif
