// A spanning set on the projectivized CM cone. Evaluate only for G < a.
// Translation +v for one Cartesian momentum, -v for the fifth, then normalize.
static V axis3(int d){
 return d==0?V{1,0,0,0}:d==1?V{0,1,0,0}:V{0,0,1,0};
}
static double shifted(const event &p,event &q,int i,int j,double d,double &N){
 q=p;
 for(int id:{i,j})if(id>=0){
  auto v=axis3(id%3)*d;
  q[id/3]=q[id/3]+v;q[4]=q[4]-v;
 }
 N=0;double J=1;
 for(int k=0;k<5;k++){
  q[k].e=sqrt(q[k].norm2());N+=q[k].e;J*=p[k].e/q[k].e;
 }
 for(auto& v:q)v=v*(1/N);
 // The factor det(1+d v grad N)=1+d*d_v N is canceled in contracted divergence by N(q).
 return J/pow(N,7);
}
static double falt(const event &p,int k,double h,double a){
 evt A,B;double g2=0;
 for(int j=0;j<5;j++){
  collect(p,A,j,-1,h,0+gatecut);collect(p,B,j,-1,-h,gatecut);
  double g=(A.t[k]-B.t[k])/(2*h);g2+=g*g;
 }
 double u=max(0.,1-g2/a);return u*u;
}
static double extra(const event &p,int k,double t,double w,double h,double cut,double a){
 // On the affine cone write T(p)=logit z(p), grad T=p-homogeneous of degree -1.
 // For D_i = partial_i - partial_5, div_Pi(sum D_i beta w T_i / sum T_i^2)
 // is the flat divergence with measure product 1/E, when w is lifted with degree -7.
 double scale=1;for(auto u:p)scale=min(scale,u.e);
 double d=scale*min(3.e-5,h);
 evt A,B;event q;
 double g[12],diag[12],tr=0,b=0,G=0,gw=0;
 for(int i=0;i<12;i++){
  double N,J=shifted(p,q,i,-1,d,N);
  collect(q,A,-1,-1,0,cut);
  double wa=A.w[k]*J*falt(q,k,h,a);
  J=shifted(p,q,i,-1,-d,N);
  collect(q,B,-1,-1,0,cut);
  double wb=B.w[k]*J*falt(q,k,h,a);
  g[i]=(A.t[k]-B.t[k])/(2*d);
  diag[i]=(A.t[k]+B.t[k]-2*t)/(d*d);
  gw+=g[i]*(wa-wb)/(2*d);
  tr+=diag[i];G+=g[i]*g[i];b+=g[i]*g[i]*diag[i];
 }
 for(int i=1;i<12;i++)for(int j=0;j<i;j++){
  double N;shifted(p,q,i,j,d,N);collect(q,A,-1,-1,0,cut);
  shifted(p,q,i,j,-d,N);collect(q,B,-1,-1,0,cut);
  b+=g[i]*g[j]*((A.t[k]+B.t[k]-2*t)/(d*d)-diag[i]-diag[j]);
 }
 return (gw+w*(tr-2*b/G))/G;
}
