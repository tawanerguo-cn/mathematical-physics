// Unrenormalized direct tree and one-bubble RV, d=4-2eps. See derivations/v4f.md.
#define EXCH_LIBRARY
#include "exch.cpp"  // Gauss nodes, pi
const R z2=pi*pi/6,b=2.L/3,c=5.L/3,k2=28.L/9-3.5L*z2;
struct Jet {R x,y,t=0;};
struct Sum{
    R t[3]={},v[3]={};
    void contact(R w,Jet T,R logd,R logu){
        // coefficient of delta at lambda=0 for tree and u^(-eps) weighted tree
        for(int i=0;i<2;++i){
            R l=logd+i*logu;
            R *a=i?v:t,q=-w/(1+i);
            a[0]+=q*T.x;
            a[1]+=q*(T.y-l*T.x);
            a[2]+=q*(T.t-l*T.y+l*l*T.x/2);
        }
    }
    void cut(R w,R diff,R deriv,R logu){
        t[1]+=w*diff;
        t[2]+=w*deriv;
        v[1]+=w*diff;
        v[2]+=w*(deriv-logu*diff);
    }
    void output()const{
        for(R x:t)printf(" %.19Lg",x);
        printf(" %.19Lg %.19Lg %.19Lg",-2*b*v[0],-2*b*(v[1]+c*v[0]),-2*b*(v[2]+c*v[1]+k2*v[0]));
    }
};
Jet F(R A,R B,R S,R u){
    R q=A*B-u,e=q*(1/(A*A)+1/(B*B));
    return {e+2*(1+u)*S/(A*B),-e-2*q/(A*B)};
}
Jet PP(R A,R B,R S,R u){
    Jet v=F(A,B,S,u);
    // P=exp(2 gamma eps)/Gamma(2h) times 2h/(2h+1)
    return {b*v.x,b*(v.y+c*v.x),b*(v.x*(28.L/9-2*z2)+c*v.y)};
}
Jet PS0(R A,R U,R V,R r,R s){
    Jet f=F(A,U,V,0);
    R t=-2*r*s,g=1+t;
    return {g*f.x,g*f.y+t*f.x,t*(f.x+f.y)-z2*g*f.x};
}
Jet PS(R A,R U,R V,R r,R s,R y,R l,R j){
    R u=A*r*l,P=2*r*U+u,Q=r*(2-l),Y=A*(Q-1);
    R W=V+y,m=U*j+l*W;
    R f2=4*U*V*s*l*j;
    R delta=(U*j-W*l)*(U*j-W*l)+4*U*(y+V*r)*l*j;
    R D=sqrtl(delta),J=1/D,I=m*J/delta;
    R d=r*l*(A+U-(2-l)*(W-U));
    R diff=((d*d+Q*Q*f2)*m+2*d*Q*f2)*J/delta-Q*Q*f2/((m+D)*D);
    R L=log1pl(f2/(2*D*(m+D)));
    R J1=2*L*J,I1=2*(m*L+f2/(m+D))*J/delta;
    R H=A*J+m/A-u*(1/(A*A)+I);
    R coeff=2*(2+u)*(1-A+u)+P*P+Y*Y;
    R zer=(H+(coeff*J-2*(2+u+P)+m)/A-diff/u)/2;
    R der=(A*J1-u*I1+coeff*J1/A-P*(P*I1-2*Q*J1)/u)/2;
    der+=-H-1-(u*((u-A)*J-1)+Y*(P*J-1))/A;
    return {zer,der};
}
Jet SS(R t,R y,R z,R u,R S,R l,R j){
    R K=t+y,d=t-y,V=d*d+4*t*y*(1-z),v=sqrtl(V);
    R H=2*u/(K+v),A=H+v*j,B=H+v*l;
    R X=d*(u*(K-2)+(K-2*u)*B)/V,Y=d-X;
    R var=2*S*u*(4*t*y*(1-z)/V)*l*j;
    R q=A*B-u,h=q*(1/(A*A)+1/(B*B));
    R diff=X/B-Y/A,tt=1/B+1/A;
    R zer=(h+(2*(2+u)*S+X*X+Y*Y+2*var)/(A*B)-(diff*diff+tt*tt*var)/u)/2;
    R der= -h-1-(u*(S-1)+X*Y-var)/(A*B)+var*(2/(A*B)-tt*tt/u)/2;
    return {zer,der};
}
void direct(R z,int n,int power){
    Sum pp,ps,ss;
    const auto grid=mapped(gauss(n),power);
    for(auto [t,A,wt]:grid){
        R L=A+(1-z)*t,U=A*z*t/L,V=t*(1-z)/L;
        R J=wt*t*t*A*A/(2*L*L*L),D0=z*(1-z)*t*t*A*A/(L*L);
        Jet p0=PP(A,V,U,0);
        R ld=logl(D0*A);
        pp.contact(J,p0,ld,logl(A));
        for(auto [r,s,wr]:grid){
            R y=A*r/L,D=D0*r*r,m=A*s;
            Jet p=PP(A,V+A*s/L,U*r,m);
            R diff=r*r*p.x-p0.x;
            pp.cut(J*wr/s,diff,r*r*(p.y-2*logl(r)*p.x)-p0.y-logl(D0*m)*diff,logl(m));
            R q=4*J*wr*r,Jss=J*wr*r*A/U;
            Jet pz=PS0(A,U,V,r,s);
            R lp=logl(D*m),lu=logl(A*r);
            ps.contact(q,pz,lp,lu);
            R split=U/(U+V+y),right=(V+y)/(U+V+y);
            for(auto [a,ac,w]:grid){
                Jet ss1=SS(t,y,z,U*r,m,a,ac);
                ss.cut(Jss*w,ss1.x,ss1.y-logl(D*m*a*ac)*ss1.x,logl(U*r));
                auto one=[&](R l,R j,R weight){
                    Jet v=PS(A,U,V,r,s,y,l,j);
                    R sub=v.x-pz.x;
                    ps.cut(q*weight/l,sub,v.y-pz.y-(lp+logl(l))*sub-logl(j)*v.x,lu+logl(l));
                };
                one(split*a,right+split*ac,w*split);
                one(split+right*a,right*ac,w*right);
            }
        }
    }
    printf("%.18Lg",z);pp.output();ps.output();ss.output();printf("\n");fflush(stdout);
}
#ifndef V4F_POINT
int main(int argc,char **argv){
    int n=argc>1?atoi(argv[1]):12,p=argc>2?atoi(argv[2]):4;
    R z;while(scanf("%Lf",&z)==1){
        if(!(z>0&&z<1&&n>=4&&p>=1)) throw std::invalid_argument("bad arguments");
        direct(z,n,p);
    }
}
#endif
