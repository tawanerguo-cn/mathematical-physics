// Add eight channels resolving the joint soft-quark and soft-5 region.
using Perm=array<int,5>;
static Perm order(int r){
 int q=r/4, k=2+r%2;
 return Perm{1-q,k,5-k,(r&2)?4:q,(r&2)?q:4};
}
static constexpr double mq=.375;
static event mixed_draw(double *x){
 if(x[0]<mq){
   event a={},b={};
   auto h=order(int(x[0]*8/mq));soft[0].emit(a,x);
   for(int i=0;i<5;i++)b[h[i]]=a[i];
   return b;
 }
 double xx[9];memcpy(xx,x,sizeof(xx));xx[0]=(x[0]-mq)/(1-mq);
 return draw(xx);
}
static Real mixed_density(const Inv &s){
 Real rho=density(s)*(1-mq);
 for(int j=0;j<8;j++){
   auto h=order(j);Inv f{};
   for(int a=0;a<5;a++)for(int b=0;b<5;b++)f.s[a][b]=s.s[h[a]][h[b]];
   rho+=mq/8*soft[0].density(f);
 }
 return rho;
}
// A half turn for the collinear first harmonic of a quark pair, a quarter
// turn (two signs selected involutively) for the polarised gluon pair.
static bool pair_turn(event&p,Inv&s,Real m){
 if(s.s[2][3]==m)return twirl(p,s,m);
 for(int i=0;i<5;i++)for(int j=i+1;j<5;j++)if(s.s[i][j]==m){
   V P=p[i]+p[j],a=P.unit();a.e=0;
   V v=p[i];p[i]=a*(2*v.dot3(a))-v;p[i].e=v.e;p[j]=P-p[i];
   for(int l=0;l<5;l++)if(l!=i&&l!=j)for(int k:{i,j})
    if((p[k]*(1/p[k].e)-p[l]*(1/p[l].e)).norm2()*p[k].e*p[l].e<m)return false;
   return true;
 }
 return false;
}
