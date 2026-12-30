// Fixed-point azimuthal moments for validation, no outer Jacobians.
#define V4F_POINT
#include "v4f_direct.cpp"
#include "v4f_exchange.cpp"
int main(){
    R z,t,r,l;
    while(scanf("%Lf %Lf %Lf %Lf",&z,&t,&r,&l)==4){
        R A=1-t,L=1-z*t,U=A*z*t/L,V=t-U,y=A*r/L,m=A*(1-r),g=z*t*y;
        Jet ps=PS(A,U,V,r,1-r,y,l,1-l),ss=SS(t,y,z,g,m,l,1-l);
        printf("%.19Lg %.19Lg %.19Lg %.19Lg",ps.x,ps.y,ss.x,ss.y);
        R a=t-g,b=y-g,Z=g*m/(a*b);
        Projector node{g,a,b,m,Z,1-Z,logl(l*(1-l))};
        Total out[4];node.add(l,1-l,fabsl(l-Z),l<Z?-1:1,1,out);
        for(auto q:out)printf(" %.19Lg %.19Lg",q.tree,q.eps);
        printf("\n");
    }
}
