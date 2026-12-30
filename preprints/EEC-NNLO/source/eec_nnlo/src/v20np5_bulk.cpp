// Exact positive-domain detector coordinates on all four untransported bulk terms.
// The original implementation supplies the event, AP, triple and corner kernels.
#include "v20bulk.cpp"
#include "v20np5_guard.hpp"
namespace np5bulk {
V fixed(int chart,const E&in,R t,R u,R c,R d,R cd,R target,R a,int orientation,int ext,int which){
    auto D=metric(chart,t,u,c,d,cd);
    V sum{};
    int pair=0;
    for(int m=0;m<5;m++)for(int n=m+1;n<5;n++,pair++){
        if(which>=0&&pair!=which)continue;
        int i=orientation?m:n,j=orientation?n:m;
        R g=D[i][j]; if(g<=0)continue;
        for(int M=1;M<=31;M++){
            if(!(M>>i&M>>j&1)||__builtin_popcount(M)<3)continue;
            R U=0,V=0,W=0;
            for(int k=0;k<5;k++)if(k!=i&&k!=j&&(M>>k&1)){
                U+=D[i][k]*in[k];V+=D[j][k]*in[k];
                for(int l=0;l<k;l++)if(l!=i&&l!=j&&(M>>l&1))W+=D[k][l]*in[k]*in[l];
            }
            if(U<=0||V<=0)continue;
            R z=target,w=a,H=0;
            if(target<0){
                H=W+U*in[i]+V*in[j]+g*in[i]*in[j];
                z=g*H/((U+g*in[j])*(V+g*in[i]));
                if(z<=0||z>=1)continue;
            }
            R delta=z-g*W/(U*V);
            if(delta<=0)continue;
            R h=1-z;
            if(target<0)w=h*g*in[j]/(U*delta);
            if(w<=0||w>=1)continue;
            E q=in;
            q[j]=w*U*delta/(h*g);
            q[i]=(1-w)*V*delta/(g*(h+w*delta));
            chosen=M;
            measured=delta/(2*h*z*z*(h+w*delta));
            if(target<0){
                // Restore the test by the forward transformation.  The determinant
                // for (log e_i, log e_j) -> (z,w) is h e_i g w/(V+g e_i).
                measured*=h*g*in[i]*w/(V+g*in[i])*6*z*h;
            }
            plusv(sum,ext>=3?np5guard::guarded(chart,q,t,u,c,d,cd,ext):unit(chart,q,t,u,c,d,cd,ext));
        }
    }
    chosen=0;
    return sum;
}
}
API void np5_bulk(int n,int chart,double*args,double*dst,int rot,int orientation,int ext,double z,int which,double tol){
    chosen=0;moment=0;
    np5guard::info={};np5guard::tol=tol;
    for(int a=0;a<n;a++,args+=10){
        E e{};for(int i=0;i<5;i++)e[i]=args[i];
        R t=args[5],u=args[6];
        Parts p{};
        for(int k=0;k<rot;k++)for(int l=0;l<rot;l++){
            R x=args[7]+k*rr::pi/2,y=args[8]+l*rr::pi/2;
            R c=cos(x),d=cos(chart?x+y:y),cd=cos(chart?y:x-y);
            for(int r=0;r<4;r++)
                plusv(p[r],np5bulk::fixed(chart,e,r&2?0:t,r&1?0:u,c,d,cd,z,args[9],orientation,ext,which),1.L/(rot*rot));
        }
        for(auto&v:p)for(R x:v)*dst++=double(x);
        for(int i=0;i<5;i++)*dst++=double(p[0][i]-(u<1)*p[1][i]-(t<1)*p[2][i]+(t<1&&u<1)*p[3][i]);
    }
}
