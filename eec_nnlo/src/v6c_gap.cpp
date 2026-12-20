// Paired difference induced by the historical event-shape floor C>=1e-5.
// Only subtracted events below the floor have to call their antenna functions.
#include "log.hpp"
extern "C" {
extern Real yij5_[5][5], yij4_[4][4];
extern V pmom_[5],pcut_[5];
Real vs1bc1on2_(int*,int*,int*,int*,Real*);
Real a345qs_(int*,int*,int*,int*,int*,Real*);
Real a345qds_(int*,int*,int*,int*,int*,Real*);
Real aaaas_(int*,int*,int*,int*,int*,Real*);
Real aaaads_(int*,int*,int*,int*,int*,Real*);
}
static Real obs(int n,V*p){
    Real w=0;
    for(int i=1;i<n;i++)for(int j=0;j<i;j++){
        V a=p[i]*(1/p[i].e),b=p[j]*(1/p[j].e);
        w+=p[i].e*p[j].e*(a-b).norm2()*(a+b).norm2()/4;
    }
    return w;
}
extern "C" void ecuts_(int*n,Real*x,int*ok){*x=obs(*n,pcut_);*ok=3**x<1e-5L;}
extern "C" void bino_(){abort();}
extern "C" void distrib_(Real*x){*x=1;}
extern "C" Real rli2_(Real*x){
    Real y=min(*x,1-*x),a=0;
    for(int i=70;i>0;--i)a=y*(a+Real(1)/(i*i));
    if(*x>.5)a=PI6*PI6/6-a-(*x<1?log(*x)*log(1-*x):0);
    return a;
}
extern "C" void gap(int n,int count,double*x,double*out){
    auto r=histories(n);
    int a=1,b=2,c=3,d=4,e=5;
    Real zero=0;
    for(int k=0;k<count;k++,x+=n==4?6:9,out+=6){
        event p={};Inv s={};
        double u[9];copy(x,x+(n==4?6:9),u);
        for(int j:{1,2,3,4,6,7})if(n==5||j<=4)u[j]=sqrt(D6*expm1(W6*x[j]));
        r[int(x[0]*r.size())].emit(n,p,u);
        if(s.fill(p,n)<1e-6L)continue;
        Real inv=0;
        for(const auto& h:r)inv+=h.density(n,s);
        Real jac=r.size()/inv;
        for(int i=0;i<n;i++){
            pmom_[i]=p[i];
            for(int j=0;j<n;j++){
                yij5_[i][j]=s.s[i][j];
                if(n==4)yij4_[i][j]=s.s[i][j];
            }
        }
        out[4]=jac;
        out[5]=(3*obs(n,p.data())<1e-5L);
        if(n==4){out[0]=jac*vs1bc1on2_(&a,&b,&c,&d,&zero)/8;continue;}
        out[0]=jac*a345qs_(&a,&b,&c,&d,&e,&zero)/192;
        out[1]=jac*a345qds_(&a,&b,&c,&d,&e,&zero)/192;
        out[2]=-jac*aaaas_(&a,&b,&c,&d,&e,&zero)/16;
        out[3]=-jac*aaaads_(&a,&b,&c,&d,&e,&zero)/16;
    }
}
