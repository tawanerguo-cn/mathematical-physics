// Remove the two moving poles of each of the six large-angle terms by
// a paired, cut-invariant harmonic in rest(I+K). 1-based callback ids.
static Real support=1.e-10L;
struct Fix10 {
 Real old=0,stable=0,pole=0;
 bool flag=false;
};
static Fix10 fixes[6];
static int ids[6][2]={{35,79},{36,80},{37,77},{38,78},{48,90},{47,89}};
static int cursor=0,used=0;
static Real subraw,subcheck,dspin,dsoft,uncorrected;
static Real inv10(V a,V b){
 return (a*(1/a.e)-b*(1/b.e)).norm2()*a.e*b.e;
}
static Real h10(Real t,Real X){
 Real a,b,c;Gg::map(t*X,(1-t)*X,1-X,a,b,c);
 return a*t+c*(1-t);
}
static Real jac10(Real t,Real X){
 Real a,b,c;Gg::map(t*X,(1-t)*X,1-X,a,b,c);
 Real u=t*X,v=X-u;
 Real rho=sqrt(1+4*t*(1-t)*u*v/(1-X));
 Real dr=4*X*X*t*(1-t)*(1-2*t)/((1-X)*rho);
 Real da=.5*(dr/(1-v)+2*v/(1-v)-X*(1+rho-2*b)/((1-v)*(1-v)));
 Real dc=.5*(-dr/(1-u)+2*u/(1-u)+X*(1-rho-2*b)/((1-u)*(1-u)));
 return 1/(a-c+da*t+dc*(1-t));
}
static Real ant10(V i,V j,V k,bool qq){
 Real a=inv10(i,k),b=inv10(i,j),c=inv10(j,k),s=a+b+c;
 if(qq)return (b/c+c/b+2*a*s/(b*c))/s;
 return 2*a/(b*c)+((a*c+c*c)/b+b*a/c+2.5L*s+.5L*c)/(s*s);
}
static void fix10(const event&p,int id){
 bool qq=id>=4;
 int i=id==2||id==3,j=id%2?4:2,k=qq?1:3,g=6-j,l=qq?3:1-i;
 V G=p[g],L=p[l],P=p[i]+p[j]+p[k];
 Real A=inv10(p[i],p[j]),B=inv10(p[j],p[k]),C=inv10(p[i],p[k]);
 Real S=A+B+C,X=(A+B)/S,t=A/(A+B),M=sqrt(S);
 Real a,b,c;Gg::map(A/S,B/S,C/S,a,b,c);
 V I=p[i]*a+p[j]*b+p[k]*c,K=p[i]*(1-a)+p[j]*(1-b)+p[k]*(1-c);
 Real U=inv10(I,G),V0=inv10(K,G),D=U+V0+S;
 Gg::map(U/D,V0/D,S/D,a,b,c);
 V m=I*a+G*b+K*c,n=I*(1-a)+G*(1-b)+K*(1-c);
 auto boost=[&](V y){
   Real dot=y.dot3(P);
   V z=y+P*((dot/(M+P.e)-y.e)/M);
   z.e=(y.e*P.e-dot)/M;return z;
 };
 auto unit=[](V y){y=y.unit();y.e=0;return y;};
 auto x=[](V y,V z){return (y-z).norm2()/4;};
 V q=unit(boost(p[j])),r=unit(boost(m)),s=unit(boost(n));
 Real cap=min({X,1-X,16*S,16*U,16*V0});cap=cap*cap/16;
 if(min(x(q,r),x(q,s))>=cap)return;
 V ih=unit(boost(I)),kh=ih*(-1),lh=unit(boost(L));
 if(x(q,s)<x(q,r))swap(r,s);
 Real rr=x(q,r);
 Real amax=min({x(r,s),x(r,ih),x(r,kh),x(r,lh),x(r,unit(boost(G)))});
 if(16*rr>=amax*amax)return;
 Real R=sqrt(rr),u=sqrt(1-rr);
 V e=unit(q-r*q.dot3(r)),opp=r*(2*q.dot3(r))-q;
 Real h=x(ih,opp),lo=0,hi=1;
 for(int iter=0;iter<65;iter++){
    Real y=(lo+hi)*.5;if(h10(y,X)>h)hi=y;else lo=y;
 }
 Real T=(lo+hi)*.5;
 Gg::map(T*X,(1-T)*X,1-X,a,b,c);
 V io=ih*(M/2),ko=kh*(M/2);io.e=ko.e=M/2;
 V jo=opp*(M*X/2);jo.e=M*X/2;
 Real si=b*T*X+c*(1-X);
 V ii=io*(1-X*(1-T)-si)+ko*si-(jo-(io*(1-h)+ko*h)*X)*((b-c)/(a-c));
 V kk=io+ko-ii-jo;
 event other={ii,jo,kk,boost(G),boost(L)};Inv f{};
 if(!(f.fill(other,5)>support))return;
 auto compatible=[](Real a,Real b){return max(a,b)<2*min(a,b);};
 for(int k=0;k<3;k++)for(int l=3;l<5;l++){
   Real e0=inv10(p[k==0?i:(k==1?j:(qq?1:3))],l==3?G:L);
   if(!compatible(e0,f.s[k][l]))return;
 }
 Real ratio=min(Real(1),jac10(T,X)/jac10(t,X));
 auto E=[&](V Y,V Z){return x(Y,Z)/(x(q,Y)*x(q,Z));};
 auto rem=[&](V y){
  Real H=x(r,y),z=1-2*H,v=e.dot3(y);
  return (u*v*v/H-R*z*v/H-R*v/(1+u)-z)/(H+rr*z-R*u*v)+(1-ratio)*v/(R*H);
 };
 Real reg=rem(s)-rem(lh)-E(s,lh)-E(ih,kh)+E(ih,lh)+E(kh,lh);
 V tree[3]={m,n,L};
 Real H=ant10(I,G,K,qq)*ant10(m,qq?L:n,qq?n:L,true)*measure(3,tree)*(qq?1:-1)/32;
 Real pole=e.dot3(s*(1/x(r,s))-lh*(1/x(r,lh)))/R*ratio;
 Real base=H*(ant10(p[i],p[j],p[k],qq)+2*reg/(S*X*X));
 Real omitted=H*2*pole/(S*X*X);
 fixes[id]={base+omitted,base,omitted,true};
 used++;
}
extern "C" void cap10(Real *in,Real *out,double cut){
 event p;memcpy(p.data(),in,sizeof(p));support=cut;
 for(int i=0;i<6;i++){
  fixes[i]=Fix10{};fix10(p,i);
  out[3*i]=fixes[i].old;out[3*i+1]=fixes[i].stable;out[3*i+2]=fixes[i].pole;
 }
}
