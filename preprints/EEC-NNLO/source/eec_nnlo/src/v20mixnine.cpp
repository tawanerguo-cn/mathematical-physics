// End-point sampling of the ij term using the exact support in the i azimuth.
#include "v20mixgg.cpp"
extern "C" void ijcut(int n,const double*u,double*out,double zz,int mode){
  using namespace mixgg;
  const T z=zz, d=2*std::asin(std::sqrt(z))/pi;
  for(int k=0;k<n;k++,u+=7,out+=4){
    Shape a(u,z,1e-30,0);
    const T U=smooth(u[0]),V=smooth(u[1]),A=smooth(1-u[0]),B=smooth(1-u[1]);
    const T hj=u[3],lo=std::atan(-hj/d),hi=std::atan((1-hj)/d);
    const T r=lo+(hi-lo)*u[2],ti=(mode&1)?hj+d*std::tan(r):T(u[2]);
    const T jacobi=(mode&1)?d*(hi-lo)/sq(std::cos(r)):1;
    const T gi=smooth(ti),gj=smooth(hj),fi=smooth(1-ti),fj=smooth(1-hj);
    if(mode&4) a.phi=cis(pi*u[6]);
    auto eval=[&](T u0,T v0,T aa,T bb){
      T phase=1;
      if(mode&2){
        const T R=2*std::sqrt(u0*v0),E=aa+bb*u0;
        const T F=2*E*std::sqrt(gi*fi*gj*fj),CJ=z*(1-R*std::sqrt(gj*fj)*a.phi.r);
        const T a0=CJ-E*(gi*fj+gj*fi),b=F*a.phi.r-CJ*R*std::sqrt(gi*fi),c=F*a.phi.i;
        const T norm=std::sqrt(b*b+c*c);
        if(a0<=-norm)return Node{};
        const T cut=a0>=norm?pi:std::acos(-a0/norm);
        phase=cut/pi;
        a.psi=cis((2*u[5]-1)*cut)*(norm?C(b/norm,c/norm):C(1));
      }
      auto ans=a.independent(gi,fi,gj,fj,u0,v0,aa,bb);
      ans.f*=phase;
      return ans;
    };
    const auto f=eval(U,V,A,B),s=eval(0,0,1,1);
    auto t=s.series();
    for(int i=0;i<3;i++)out[i]=jacobi*t[i];
    out[3]=jacobi*(f.f-splitting(U)*splitting(V)*s.f)*jac(u[0])*jac(u[1])/(U*V);
  }
}
