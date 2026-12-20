// Joint spin counterterm for soft j and a collinear (k,l) pair. The two
// harmonics individually have zero azimuthal integral around mapped I.
struct Spin {
#if WINDOW
 Win win;
#endif
 Real u=0;
 Real shifted=0;
 int accepted=0;
 Spin(const event &p,int cuts) {
  Inv f{};f.fill(p,5);auto &s=f.s;
  for(auto [i,j,k,l]:gc){
   const int r=1-i;
   Real S0=s[i][j]+s[i][k]+s[j][k], A,B,C;
   Gg::map(s[i][j]/S0,s[j][k]/S0,s[i][k]/S0,A,B,C);
   V I=p[i]*A+p[j]*B+p[k]*C;
   V K=p[i]*(1-A)+p[j]*(1-B)+p[k]*(1-C);
   auto inv=[](V a,V b){return (a*(1/a.e)-b*(1/b.e)).norm2()*a.e*b.e;};
   Real h=inv(K,p[l]), d=inv(I,p[l]), b=S0+d, a=inv(I,p[r]);
   Real S=b+h;
   V P=p[i]+p[j]+p[k]+p[l];
   V e=p[r]-P*(a/b);
   Real ee=e.norm2()-e.e*e.e;
   if(!(ee>0))continue;
   Real t=inv(I,p[k]);
   auto harm=[&](V k_,Real t_,Real h_) {
     V v=k_*(1/t_)-p[l]*(1/d);
     Real ve=v.dot3(e)-v.e*e.e;
     return 2*ve*ve*(t_*d)/(ee*h_)-1;
   };
   Real chi=harm(K,S0,h), chi0=harm(p[k],t,s[k][l]);
   Real x=S0/b,g=s[i][j],w=s[i][k],v=s[j][k];
   Real sd=2*w/(g*v)+((w*v+v*v)/g+g*w/v+2.5L*S0+v/2)/(S0*S0);
   Real coeff=sd*.5L*a*a*x*(1-x)/((a+S)*(1-S)*(1-a));
   if(cuts){
    // Accept only if all spectator edges are larger than the minimum
    // internal edge throughout the rigid rotation around I in rest(P).
    Real z=2,q=s[r][i]+s[r][j]+s[r][k]+s[r][l];
    for(int m:{i,j,k,l})for(int n:{i,j,k,l})if(m<n)z=min(z,s[m][n]);
    Real ca=1-2*S*a/(b*q),sa=sqrt(max(Real(0),1-ca*ca));
    bool ok=true;
    for(int m:{i,j,k,l}){
      Real T=s[m][i]+s[m][j]+s[m][k]+s[m][l];
      Real cb=1-2*S*inv(I,p[m])/(b*T),sb=sqrt(max(Real(0),1-cb*cb));
      if(q*T/(2*S)*(1-ca*cb-sa*sb)<=z){ok=false;break;}
    }
    if(!ok)continue;
   }
   accepted++;
   shifted+=coeff*chi/h;
   Real common=coeff*(chi/h-chi0*t/(S0*s[k][l]));
   u+=common;
#if WINDOW
   win=win+at_three(a,S)*common;
#endif
  }
 }
};
extern "C" void probe(Real *in,Real *out) {
 event p;memcpy(p.data(),in,sizeof(p));
 out[0]=value(p);out[1]=real;
 for(int i=0;i<2;i++){
   Spin s(p,i);
   out[2+3*i]=s.u;out[3+3*i]=s.shifted;out[4+3*i]=s.accepted;
 }
}
