// Compiled after the vector and phase-space classes from v5c_moment.cpp.
static vector<History> histories(int n) {
  vector<History> r;
  for(int g=2;g<n;++g)for(int h=2;h<n;++h)if(g!=h) {
    int k=n==5?9-g-h:-1;
    Step a={0,g,1};
    for(auto b:{Step{0,h,1},Step{0,h,g},Step{1,h,g},Step{g,h,0},Step{g,h,1}}) {
      if(n==4)r.emplace_back(a,b,Step{-1,-1,-1});
      else for(int i:{0,1,g,h})for(int j:{0,1,g,h})if(i!=j)r.emplace_back(a,b,Step{i,k,j});
    }
  }
  return r;
}
// Draw exactly the gluon-pair invariant of the mapped A40, then insert
// the first unresolved gluon by the inverse three-to-two antenna map.
struct Gg {
 int i,j,k,l; // i quark, j out, k adjacent, l other gluon
 static inline void map(Real u,Real v,Real w,Real &a,Real &b,Real &c){
   b=v/(u+v);
   Real rho=sqrt(1+4*b*(1-b)*u*v/w);
   a=.5*(1+rho+v*(1+rho-2*b)/(u+w));
   c=.5*(1-rho+u*(1-rho-2*b)/(v+w));
 }
 static constexpr double low=1.e-6;
 void emit(event&p,const double*x)const{
   p[0]={0,0,.5,.5};p[1]={0,0,-.5,.5};
   Step{0,l,1}.emit(p,x[1],x[2],0,2);
   Step{l,k,i}.emit(p,sqrt(low+(1-low)*x[3]*x[3]*x[3]),x[4],x[5],2);
   V I=p[i],K=p[k],ni=I*(1/I.e),nk=K*(1/K.e);
   Real sh=.25*(ni-nk).norm2(),ch=.25*(ni+nk).norm2(),S=4*I.e*K.e*sh;
   V t1=ni.cross(nk).unit(),t2=(ni+nk)*(.5/sqrt(ch*sh));t2.e=sqrt(ch/sh);
   Real u=x[6]*x[6],v=(1-u)*x[7]*x[7],w=1-u-v,a,b,d;
   map(u,v,w,a,b,d);
   Real si=b*u+d*w,ri=u+w-si,sj=a*u+d*v,rj=u+v-sj;
   V perp=(t1*cos(2*M_PI*x[8])+t2*sin(2*M_PI*x[8]))*sqrt(S*sj*rj);
   p[j]=I*rj+K*sj+perp;
   p[i]=I*ri+K*si-perp*((b-d)/(a-d));
   p[k]=I+K-p[i]-p[j];
 }
 Real density(Inv f)const{
   auto &s=f.s;
   Real S=s[i][j]+s[k][j]+s[i][k],u=s[i][j]/S,v=s[k][j]/S,w=s[i][k]/S,a,b,c;
   map(u,v,w,a,b,c);
   for(int r:{l,1-i}){
     Real g=s[i][r],h=s[j][r],d=s[k][r];
     s[i][r]=s[r][i]=a*g+b*h+c*d;
     s[k][r]=s[r][k]=(1-a)*g+(1-b)*h+(1-c)*d;
   }
   s[i][k]=s[k][i]=S;
   Real gamma=s[k][l]/(s[k][l]+s[i][l]+S);
   if(gamma<=low)return 0;
   Real den=Step{l,k,i}.density(f,2,1-i);
   Real x=cbrt((gamma-low)/(1-low));
   den*=2*sqrt(gamma)/(3*(1-low)*x*x);
   den*=Step{0,l,1}.density(f,2);
   return den/(4*S*sqrt(u*v*(1-u)));
 }
};
static constexpr Gg gc[]={{0,2,3,4},{1,2,3,4},{0,4,3,2},{1,4,3,2}};
static constexpr double wmix=NLEG==5?.25:0;

constexpr int J=10,T=1024,NX=T*17;
static const double centres[]={.01,.05,.1,.25,.50,.75,.90,.95,.99};
struct Row{double v[9];};
static Row grid[NX*2+4];
static void init(){
 static bool ready=false;if(ready)return;
 for(int n=-NX-1;n<=NX+2;n++)for(int j=0;j<9;j++){
   double z=centres[j],u=n/(double)T-log(z/(1-z)),v=u*u;
   grid[n+NX+1].v[j]=exp(-v*.5)*((v-10)*v+15)/(8*z*(1-z)*sqrt(2*M_PI));
 }
 ready=true;
}
static Real sums[3][J],ctwt[3][2];
static int ch,nm;
static V mom[5];
extern "C" void calc_(V*,Real*);
extern "C" void chan_(int*k){ch=*k;}
extern "C" void storemom_(int*n,V*p){nm=*n;memcpy(mom,p,nm*sizeof(V));}
static void measure(int n,V*p,Real wt){
 V d[5];for(int i=0;i<n;++i)d[i]=p[i]*(1/p[i].e);
 for(int i=1;i<n;i++)for(int j=0;j<i;j++){
  Real a=(d[i]-d[j]).norm2(),b=(d[i]+d[j]).norm2();
  Real w=wt*2*p[i].e*p[j].e;
  sums[ch][0]+=w*a*b*(1.L/8);
  double x=T*log(double(a/b));if(!(fabs(x)<NX))continue;
  int t=floor(x);double u=x-t,A=-u*(u-1)*(u-2)/6,B=(u+1)*(u-1)*(u-2)/2,
      C=-(u+1)*u*(u-2)/2,D=(u+1)*u*(u-1)/6;
  auto*g=grid+t+NX;
  for(int k=0;k<9;k++)sums[ch][k+1]+=w*(A*g[0].v[k]+B*g[1].v[k]+C*g[2].v[k]+D*g[3].v[k]);
 }
}
static bool diag=false;
static int rec[3];static Real terms[3][140],ms[3][140];
extern "C" void storewt_(Real*w){
 Real prev=sums[ch][0];measure(nm,mom,*w);
 if(diag){
  int i=rec[ch]++;terms[ch][i]=sums[ch][0]-prev;
  event p={};memcpy(p.data(),mom,nm*sizeof(V));Inv t;ms[ch][i]=t.fill(p,nm);
 }
 ctwt[ch][nm-3]+=*w;}
static void eval(event p,Real *out){
 memset(sums,0,sizeof(sums));memset(ctwt,0,sizeof(ctwt));
 Real f[9]={};calc_(p.data(),f);
 for(ch=0;ch<3;ch++){
  Real prev=sums[ch][0]; measure(NLEG,p.data(),f[ch*3]);
  if(diag)terms[ch][0]=sums[ch][0]-prev;
  Real a=f[3*ch+1],b=f[3*ch+2],c=ctwt[ch][0]+ctwt[ch][1];
  if(fabs(a+b-c)>1e-10L*(1+fabs(a)+fabs(b)+fabs(f[ch*3])))out[21]=1;
 }
 for(int k=0;k<J;++k){out[k]=sums[0][k];out[k+J]=sums[1][k]+sums[2][k];}
 out[20]=sums[2][0];
}
static void draw(event&p,const double*x,const vector<History>&r){
  if(x[0]<wmix)gc[int(x[0]*4/wmix)].emit(p,x);
  else r[int((x[0]-wmix)*r.size()/(1-wmix))].emit(NLEG,p,x);
}
extern "C" void inspect(double*x,Real*q,Real*out,Real*amps,int*counts){
 init();auto r=histories(NLEG);event p={};
 if(x)draw(p,x,r);
 else memcpy(p.data(),q,sizeof(p));
 memcpy(q,p.data(),sizeof(p));
 diag=true;
 for(int i=0;i<3;i++)rec[i]=1;
 Real f[22]={};eval(p,f);diag=false;
 memcpy(out,terms,sizeof(terms));memcpy(out+420,ms,sizeof(ms));memcpy(counts,rec,sizeof(rec));
 calc_(p.data(),amps);
}
// A norm-preserving involution cancels cos(2 phi) terms in the small-angle region.
static bool twirl(event &p, Inv &s, Real m){
 int i=-1,j=-1;
 for(int a=2;a<NLEG;a++)for(int b=a+1;b<NLEG;b++)if(s.s[a][b]==m){i=a;j=b;}
 if(i<0||m>.035L*(p[i].e+p[j].e)*(p[i].e+p[j].e))return false;
 V P=p[i]+p[j],a=P.unit(),v=p[i];a.e=0;
 V e=a.cross(p[0]),f=a.cross(e);
 Real h=fabs(e.dot3(v))>=fabs(f.dot3(v))?1:-1;
 p[i]=a*v.dot3(a)+a.cross(v)*h;p[i].e=v.e;p[j]=P-p[i];
 for(int l=0;l<NLEG;l++)if(l!=i&&l!=j)for(int k:{i,j})
  if((p[k]*(1/p[k].e)-p[l]*(1/p[l].e)).norm2()*p[k].e*p[l].e<m)return false;
 return true;
}
// Rotate the four-particle recoil Q-p_s around the first mapped radiator I
// in its own rest frame. All internal invariants, including the DAK variables,
// are fixed. Requiring the same sector and cut bin in the image makes this an
// involution at finite cut.
static int best(const Inv&f){
  Real best=.3L;int index=-1;
  for(int t=0;t<4;t++){
    auto [i,j,k,l]=gc[t];auto&s=f.s;
    Real S=s[i][j]+s[j][k]+s[i][k],a,b,c;
    Gg::map(s[i][j]/S,s[j][k]/S,s[i][k]/S,a,b,c);
    Real m=(1-a)*s[i][l]+(1-b)*s[j][l]+(1-c)*s[k][l];
    Real d=s[i][j]*s[j][k]/S;
    Real test=m/d;
    if(test<best){best=test;index=t;}
  }
  return index;
}
static bool image(event&p){
  Inv f{};Real m=f.fill(p,5);int t=best(f);if(t<0)return false;
  auto [i,j,k,l]=gc[t];auto&s=f.s;
  Real S=s[i][j]+s[j][k]+s[i][k],a,b,c;
  Gg::map(s[i][j]/S,s[j][k]/S,s[i][k]/S,a,b,c);
  V P=p[i]+p[j]+p[k]+p[l],I=p[i]*a+p[j]*b+p[k]*c;
  Real M=sqrt(S+s[i][l]+s[j][l]+s[k][l]);
  auto boost=[&](V q,Real h){
    Real dot=q.dot3(P);V v=q+P*((dot/(M+P.e)+h*q.e)/M);
    v.e=(q.e*P.e+h*dot)/M;return v;
  };
  V r=boost(I,-1).unit();r.e=0;
  V u=boost(p[1-i],-1),v=boost(p[l],-1);
  V e=r.cross(u),g=r.cross(e);
  Real h=fabs(e.dot3(v))>=fabs(g.dot3(v))?1:-1;
  for(int w:{i,j,k,l}){
    V bq=boost(p[w],-1),q=r*bq.dot3(r)+r.cross(bq)*h;
    q.e=bq.e;p[w]=boost(q,1);
  }
  Real m2=f.fill(p,5);if(best(f)!=t)return false;
  for(Real cut:{1.e-7,1.e-6,1.e-5,1.e-4,1.e-3})if((m>cut)!=(m2>cut))return false;
  return true;
}
extern "C" int image_test(Real*q){
  event p;memcpy(p.data(),q,sizeof(p));
  if(!image(p))return 0;
  memcpy(q,p.data(),sizeof(p));return 1;
}
static void smooth(event p,Real*out,int n){
  eval(p,out);
  if(NLEG==5&&(n==15||n==25)&&image(p)){
    Real y[22]={};eval(p,y);
    for(int k=0;k<J;k++)out[k]=(out[k]+y[k])*.5L;
    out[21]+=y[21];
  }
}

extern "C" int scan(int n,int count,double cut,double *x,double *out){
  init();auto r=histories(NLEG);int bad=0;
  for(int z=0;z<count;z++,x+=NLEG==4?6:9,out+=W){
    event p={};Inv s={};
    draw(p,x,r);Real m=s.fill(p,NLEG),inv=0;
    for(const auto &g:r)inv+=g.density(NLEG,s);
    inv*=(1-wmix)/r.size();
    if(wmix>0)for(auto& h:gc)inv+=wmix/4*h.density(s);
    Real jac=1/inv;
    out[0]=jac; out[1]=m;
    if(!(m>cut)||(n>=20&&m>1.e-6L))continue;
    Real val[22]={};smooth(p,val,n);
    if(twirl(p,s,m)){
     Real alt[22]={};smooth(p,alt,n);
     for(int k=0;k<21;k++)val[k]=(val[k]+alt[k])*.5L;
     val[21]+=alt[21];
    }
    for(int k=0;k<21;k++)out[2+k]=jac*val[k];
    out[23]=val[21];
    if(!isfinite(out[2]+out[12]))bad++;
  }
  return bad;
}
