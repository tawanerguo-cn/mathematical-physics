// Bare exchange with dimensional derivative of antenna, azimuth and measure.
#ifndef EXCH_LIBRARY
#define EXCH_LIBRARY
#include "exch.cpp"
#endif
#include "v4f_poly.hpp"
struct Moments{
    R j[5],i[5],j1[5],i1[5];
    Moments(R a,R b,R D){
        // cos(n phi)/(a+b cos phi) and squared denominator, with and
        // without the insertion -2 log(2 sin phi).
        R t=-b/(a+D),v=t*t,L=log1pl(b*b/(2*D*(a+D))),r=(a+D)/(2*D);
        R tail[3]={L,0,0};
        if(v>.03L) {
            tail[1]=(L-v)/v;
            tail[2]=(tail[1]-v/2)/v;
        } else {
            for(int k=14;k>0;k--){
                tail[1]=v*(1.L/(k+1)+tail[1]);
                tail[2]=v*(1.L/(k+2)+tail[2]);
            }
        }
        R u[5]={1,t,v,t*v,v*v};
        R s[5]={0,0,1,t,v+.5L},d[5]={0,0,0,t,2*v};
        for(int n=0;n<=4;n++){
            R y=n%2?t:1;
            R rem=tail[n/2]/y, U=u[n]*L+s[n]+rem;
            R g=n*(u[n]*L-rem)+d[n]+2*r*(v*u[n]+(n%2?t:v));
            j[n]=u[n]/D; i[n]=j[n]*(a+n*D)/(D*D);
            j1[n]=U/D;   i1[n]=j1[n]*a/(D*D)+g/(D*D);
        }
    }
};
struct Total{
    R tree=0,eps=0,logij=0;
    void print()const{
        printf(" %.19Lg %.19Lg %.19Lg %.19Lg",tree,eps,-4*tree/3,2*(logij-10*tree/3-2*eps)/3);
    }
};
struct Projector{
    R g,A,B,m,Z,H,L0;
    void add(R x,R y,R distance,int side,R weight,Total out[])const{
        R r=A*x,p=A*y,c=B*(H*x+Z*y),d=B*(Z*x+H*y);
        R h=2*B*sqrtl(Z*H*x*y);
        R R0=g+r,P0=g+p+B,sum=R0+P0,s=A+m;
        R dif=B*distance,dif2=B*(y-Z);
        R e=sqrtl(R0*(R0+2*c)+dif*dif),f=sqrtl((g+p)*(g+p+2*d)+dif2*dif2);
        R ar=R0+c,ap=g+p+d;
        Moments J(ar,h,e),K(ap,-h,f);
        R w[4][5],w1[4][5];
        for(int n=0;n<5;n++){
            R v=n?.4L:.2L;
            w[0][n]=v*J.j[n];w1[0][n]=v*J.j1[n];
            w[1][n]=v*(J.j[n]+K.j[n])/sum;w1[1][n]=v*(J.j1[n]+K.j1[n])/sum;
            w[3][n]=v*J.i[n];w1[3][n]=v*J.i1[n];
            w[2][n]=(w[3][n]+w[1][n])/sum;w1[2][n]=(w1[3][n]+w1[1][n])/sum;
        }
        R v[4]={},v1[4]={};
        for(int j=0;j<5;j++){
            R Y=c+h*dct.c[j][1],U=d-h*dct.c[j][1];
            R N[]={-poly(g,Y,U,r,p,m),-poly(U,g,Y,p,m,r),-poly(U,p,m,g,Y,r),reg0(B,m,p,g,r,Y)};
            R T[]={x_trace(g,Y,U,r,p,m),x_trace(U,g,Y,p,m,r),x_trace(U,p,m,g,Y,r),reg1(B,m,p,g,r,Y)};
            for(int k=0;k<4;k++){
                R w0=0,wd=0;
                for(int i=0;i<5;i++){
                    w0+=dct.c[j][i]*w[k][i];
                    wd+=dct.c[j][i]*w1[k][i];
                }
                v[k]+=w0*N[k];
                v1[k]+=w0*T[k]+wd*N[k];
            }
        }
        // Detector 24, residue at Y=0, with (B r - g m) factored analytically.
        R a0=A*side/(R0*R0);
        R d0=a0*(1-dif*(J.j[0]+R0*J.i[0]));
        R d1=a0*(2*log1pl(h*h/(2*dif*(c+dif)))-dif*(J.j1[0]+R0*J.i1[0]));
        v[3]+=k0(B,m,p,g,r)*d0;
        v1[3]+=k1(B,m,p,g,r)*d0+k0(B,m,p,g,r)*d1;
        R denom[]={r*m*(B+m)*s*s,2*p*r*s*s,g*r*s,2*r*(B+m)*s};
        R logq[]={logl(r*m),logl(p*r),logl(g*r),2*logl(r)};
        R L=L0-logl(x*y);
        for(int k=0;k<4;k++){
            R w=weight/denom[k];
            out[k].tree+=w*v[k];
            out[k].eps+=w*(v1[k]+L*v[k]);
            out[k].logij+=w*v[k]*logq[k];
        }
    }
};
void exchange(R z,int n,int power){
    auto grid=mapped(gauss(n),power);
    Total totals[4];
    for(auto [m,u,wm]:grid){
        R v=1-z+z*m,Z=z*m/v,H=(1-z)/v;
        for(auto [t,tb,wt]:grid){
            R d=tb+v*t,x=u*t,y=u*tb/d,a=x*v/d,b=u*tb,qq=z*x*y;
            Projector row{qq,a,b,m,Z,H,1-logl(z*(1-z)*x*x*y*y*m)};
            R c=wm*wt*u*x*x*y*y/(2*d);
            for(auto [h,s,w]:grid) {
                R W=c*w;
                row.add(Z*h,H+Z*s,Z*s,-1,W*Z,totals);
                row.add(Z+H*s,H*h,H*s,1,W*H,totals);
            }
        }
    }
    printf("%.18Lg",z);for(auto q:totals)q.print();printf("\n");fflush(stdout);
}
#ifndef V4F_POINT
int main(int argc,char **argv){
    int n=argc>1?atoi(argv[1]):12,p=argc>2?atoi(argv[2]):4;
    R z;while(scanf("%Lf",&z)==1){
        if(!(z>0&&z<1&&n>=4&&p>=1)) throw std::invalid_argument("bad arguments");
        exchange(z,n,p);
    }
}
#endif
