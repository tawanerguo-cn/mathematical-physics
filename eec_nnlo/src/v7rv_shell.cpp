static Real draw(Real a,Real b,Real x,Real &w){
   Real l=log(a/(1-a)),r=log(b/(1-b)),v=1/(1+exp(-(l+x*(r-l))));
   w*=v*(1-v)*(r-l);return v;
}
extern "C" void run(int count,double*x,double*out,int lo,int hi){
 init();
 for(int t=0;t<count;t++,x+=6,out+=13){
  Real m=pow(10.L,-(lo+(hi-lo)*x[0])),w=log(10.L)*(hi-lo)*m;
  event p={};Inv s={};
  int i=0,j=2,k=3,l=1,r=0;
  if(x[1]<.03){i=0;j=1;k=2;l=3;r=1;w/=.03;}
  else if(x[1]<.61){i=2;j=3;k=0;l=1;r=2;w/=.58;}
  else w*=4/.39;
  out[0]=m;out[1]=r;
  p[i]={0,0,.5,.5};p[k]={0,0,-.5,.5};
  Real L=log((1-3*m)/(3*m)),S=3*m*exp(L*x[2]);w*=L*S;
  Real zmin=m/(S-m);
  Real z=draw(zmin,1-zmin,x[3],w);
  Real rmax=1-m*S/((1-S)*(S-m));
  Real b;
  if(r==2){
    Real A=m/(1-S),L=log1p(rmax/A);
    b=A*expm1(x[4]*L);
    w*=L*(A+b);
  }else{
    Real L=-log(1-rmax);
    b= -expm1(-x[4]*L);
    w*=L*(1-b);
  }
  Step{i,l,k}.emit(p,sqrt((1-S)*b),sqrt((1-S)*(1-b)/(1-(1-S)*b)),0,2);
  Step{i,j,k}.emit(p,sqrt(m/S),sqrt(z),x[5],2);
  Real mn=s.fill(p,4);
  if(s.s[i][j]!=mn)continue;
  w*=(1-S)*(1-m/S);
  Real val[22]={};
  eval(p,val);
  if(twirl(p,s,mn)){
    Real alt[22]={};eval(p,alt);
    for(int k=0;k<10;k++)val[k]=(val[k]+alt[k])*.5L;
  }
  out[2]=w;for(int k=0;k<10;k++)out[3+k]=w*val[k];
 }
}
