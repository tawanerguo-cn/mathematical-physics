// Numerical check against the original three-dimensional PS integrand before lambda IBP.
#define BUBBLES_LIB
#include "bubbles.cpp"
R longitudinal(R A,R U,R V,R r,R y,R lambda){
    R W=V+y,m=U*(1-lambda)+lambda*W;
    R delta=(U*(1-lambda)-W*lambda)*(U*(1-lambda)-W*lambda)+4*U*(y+V*r)*lambda*(1-lambda);
    R u=A*r*lambda,D=sqrtl(delta);
    R Fav=m/A+A/D-u/(A*A)-u*m/(D*delta)+2*(1+u)/A*((1-A+u)/D-1);
    return 3*Fav-2*PS(A,U,V,r,y,lambda);
}
int main(int argc,char **argv){
    const int n=argc>1?atoi(argv[1]):40;
    auto g=gl(n),outer=both(g,3);
    R z;
    puts("z,residue,finite");
    while(scanf("%Lf",&z)==1){
        R residue=0,finite=0;
        for(auto [t,wt]:outer){
            R A=1-t,L=1-z*t,U=A*z*t/L,V=(1-z)*t/L,T0=F(A,U,V,0);
            for(auto [r,wr]:outer){
                R y=A*r/L,jac=wt*wr*2*t*t*A*A*r/(L*L*L);
                R G0=6*r*(1-r)*T0,p=U/(U+V+y);
                residue+=jac*G0;
                R value=G0*logl(A*r);
                for(auto [x,w]:g){
                    R a=p*x*x*x*(10-15*x+6*x*x),d=p+(1-p)*x*x*x;
                    R m=longitudinal(A,U,V,r,y,a)-G0;
                    R q=longitudinal(A,U,V,r,y,d)-G0;
                    value+=w*(m*30*p*x*x*(1-x)*(1-x)/a+q*3*(1-p)*x*x/d);
                }
                finite+=jac*value;
            }
        }
        printf("%.16Lg,%.18Lg,%.18Lg\n",z,residue,finite);
    }
}
