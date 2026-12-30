// Direct integral of the matched Fff four-body remainder, at b=0.
// Linking to the CDR spin tensors avoids an unpolarized approximation to PS or SS.
#define V4F_POINT
#include "v4f_direct.cpp"
#include <iostream>
#include <iomanip>

R prim(R v) { R l=logl(v); return l*(l/2-c); }

void quadrature(R z,int n,int power) {
    auto grid=mapped(gauss(n),power);
    R pp=0,ps=0,ss=0;
    for(auto [t,A,wt]:grid) {
        R L=A+(1-z)*t,U=A*z*t/L,V=t*(1-z)/L,J=wt*t*t*A*A/(2*L*L*L);
        R pp0=PP(A,V,U,0).x;
        // Integrate (log u - c) du/u from X to the chart's u_max.
        // In PP the splitting fraction is unobserved, so average prim(X).
        pp+=J*pp0*(prim(A)-145.L/18+z2);
        for(auto [r,s,wr]:grid) {
            R y=A*r/L,m=A*s;
            R pp1=PP(A,V+A*s/L,U*r,m).x;
            pp+=J*wr/s*(r*r*pp1-pp0)*(logl(m)-c);
            R ps0=PS0(A,U,V,r,s).x,wp=4*J*wr*r;
            ps+=wp*ps0*(prim(A*r)-prim(r*s));
            R split=U/(U+V+y),right=(V+y)/(U+V+y);
            for(auto [a,ac,wa]:grid) {
                auto term=[&](R l,R j,R w) {
                    R ps1=PS(A,U,V,r,s,y,l,j).x;
                    return wp*w/l*(ps1-ps0)*(logl(A*r*l)-c);
                };
                ps+=term(split*a,right+split*ac,wa*split);
                ps+=term(split+right*a,right*ac,wa*right);
                R ss1=SS(t,y,z,U*r,m,a,ac).x;
                ss+=J*wr*r*A/U*wa*ss1*(logl(U*r)-c);
            }
        }
    }
    std::cout<<z<<" "<<2*b*pp<<" "<<2*b*ps<<" "<<2*b*ss<<std::endl;
}
int main(int argc,char**argv) {
    int n=argc>1?atoi(argv[1]):28;
    int power=argc>2?atoi(argv[2]):5;
    std::cout<<std::setprecision(20);
    R z;
    while(std::cin>>z){
        if(!(z>0&&z<1&&n>=4&&power>=1))return 2;
        if(argc>3) direct(z,n,power);
        else quadrature(z,n,power);
    }
}
