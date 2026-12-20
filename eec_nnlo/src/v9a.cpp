// Inverse antenna emission. Energy is a power variable, fraction has
// arcsine law. A step can be repeated between arbitrary surviving labels.
struct Ant {
 int i,j,k;
 static Real energy(Real x,int a){return a==2?x*x:a==3?x*x*x:a==4?x*x*x*x:x;}
 static Real deriv(Real r,int a){return a==2?2*sqrt(r):a==3?3*cbrt(r*r):a==4?4*sqrt(r)*sqrt(sqrt(r)):1;}
 void emit(event &p,Real x,Real z,Real phi,int power)const{
#if TAIL>=2
   Real R=energy(x,power),az=sin(M_PI*z*.5);az*=az;
   Step{i,j,k}.emit(p,sqrt(R*az),sqrt(R*(1-az)/(1-R*az)),phi,2);return;
#endif
   V I=p[i],K=p[k],ni=I*(1/I.e),nk=K*(1/K.e);
   Real sh=.25*(ni-nk).norm2(),ch=.25*(ni+nk).norm2(),S=4*I.e*K.e*sh;
   V t1,t2;
   if(ch<1.e-28){t1={1,0,0,0};t2={0,1,0,0};}
   else{t1=ni.cross(nk).unit();t2=(ni+nk)*(.5/sqrt(ch*sh));t2.e=sqrt(ch/sh);}
   Real r=energy(x,power),f=sin(M_PI*z*.5);f*=f;
   Real u=r*f,v=r*(1-f),w=1-r,a,b,d;
   Gg::map(u,v,w,a,b,d);
   Real si=b*u+d*w,ri=u+w-si,sj=a*u+d*v,rj=u+v-sj;
   V perp=(t1*cos(2*M_PI*phi)+t2*sin(2*M_PI*phi))*sqrt(S*sj*rj);
   p[j]=I*rj+K*sj+perp;
   p[i]=I*ri+K*si-perp*((b-d)/(a-d));
   p[k]=I+K-p[i]-p[j];
 }
 Real density(Inv& f,int power,int s1=-1,int s2=-1) const{
    auto&s=f.s;
    Real A=s[i][j],B=s[j][k],C=s[i][k],S=A+B+C;
#if TAIL>=2
    Step{i,j,k}.density(f,2,s1,s2);
#else
    if(s1>=0){
      Real a,b,c;Gg::map(A/S,B/S,C/S,a,b,c);
      for(int m:{s1,s2})if(m>=0){
        Real u=s[i][m],v=s[j][m],w=s[k][m];
        s[i][m]=s[m][i]=a*u+b*v+c*w;
        s[k][m]=s[m][k]=(1-a)*u+(1-b)*v+(1-c)*w;
      }
      s[i][k]=s[k][i]=S;
    }
#endif
    return 1/(M_PI*sqrt(A*B)*deriv((A+B)/S,power));
 }
};
struct Chain {
 Ant a,b,c;int l=-1,m=-1,s=-1;
 Chain(Ant aa,Ant bb,Ant cc):a(aa),b(bb),c(cc){
   for(int i:{0,1,a.j,b.j})if(i!=c.i&&i!=c.k){if(l<0)l=i;else m=i;}
   for(int i:{0,1,a.j})if(i!=b.i&&i!=b.k)s=i;
 }
 static constexpr int first=2,second=TAIL==0?3:2,third=TAIL==0?3:4;
 Real density(Inv f)const{
   Real r=c.density(f,third,l,m);
   r*=b.density(f,second,s);
   return r*a.density(f,first);
 }
 void emit(event&p,const double*x)const{
   p[0]={0,0,.5,.5};p[1]={0,0,-.5,.5};
   a.emit(p,x[1],x[2],0,first);b.emit(p,x[3],x[4],x[5],second);c.emit(p,x[6],x[7],x[8],third);
 }
};
static vector<Chain> paths(){
 vector<Chain> r;
 for(int g:{2,3,4})for(int h:{2,3,4})if(g!=h){
   int k=9-g-h;
   for(auto b:{Ant{0,h,1},Ant{0,h,g},Ant{1,h,g}})
    for(auto c:{Ant{0,k,1},Ant{0,k,g},Ant{1,k,g},Ant{g,k,h},Ant{0,k,h},Ant{1,k,h}})
     {
       if(TAIL==1||TAIL==2){
         bool ok=(b.k==g && (c.k==h || (c.k==g&&c.i==1-b.i)));
         if(b.k==1 && c.k==1)ok=true;
         if(!ok)continue;
       }
       r.emplace_back(Ant{0,g,1},b,c);
     }
 }
 return r;
}
static const auto histories=paths();
static Real density(const Inv &s){
  Real z=0;for(auto &r:histories)z+=r.density(s);return z/histories.size();
}
static event draw(double*x){
 event p={};histories[int(x[0]*histories.size())].emit(p,x);return p;
}
// Compare importance-weighted orbit means against two-angle pairing.
static int orbit(event p,Inv s,Real m,Real *z){
 int i=-1,j=-1;
 for(int a=0;a<5;a++)for(int b=a+1;b<5;b++)if(s.s[a][b]==m){i=a;j=b;}
 V P=p[i]+p[j],a=P.unit(),v=p[i];a.e=0;
 V para=a*v.dot3(a),perp=v-para,w=a.cross(v);perp.e=0;
 int size=(i>=2?4:2),cnt=0,mask=0;
 Real wt=0,sum=0;
#if WINDOW
 Win win{};
#endif
 for(int u=0;u<4;u+=4/size){
   if(u){
    p[i]=para+(u==1?w:u==2?perp*(-1):w*(-1));p[i].e=v.e;p[j]=P-p[i];
    s.fill(p,5);
    bool ok=true;for(int l=0;l<5;l++)if(l!=i&&l!=j)for(int k:{i,j})if(s.s[k][l]<m)ok=false;
    if(!ok)continue;
   }
   Real den=density(s);
   Est y=fold(p,mask);
   if(u==0){z[0]=1/den;z[1]=(y.old+y.ct)/den;z[2]=den;z[3]=real/den;}
   wt+=den;sum+=y.old+y.ct;cnt++;
#if WINDOW
   win=win+y.win;
#endif
 }
 z[4]=sum/wt;z[5]=cnt;z[6]=cnt/wt;
#if WINDOW
 for(int n=0;n<9;n++)z[7+n]=win.v[n]/wt;
#endif
 return 10*(i+1)+j+1;
}
extern "C" void run(int N,double*x,double*out,double cut){
#if WINDOW
 initialize();
#endif
 for(int t=0;t<N;t++,x+=9,out+=18){
   event p=draw(x);Inv s{};Real m=s.fill(p,5);out[0]=m;
   if(m<=cut)continue;
   Real z[16]={};out[1]=orbit(p,s,m,z);
   for(int k=0;k<16;k++)out[2+k]=z[k];
 }
}
extern "C" void emit(double*x,Real*out){
 event p=draw(x);memcpy(out,p.data(),sizeof(p));
}
// Expose the individual long-double images to a high-precision density replay.
extern "C" int replay_legs(double*x,Real*legs,Real*weights){
 event p=draw(x);Inv s{};Real m=s.fill(p,5);
 int i=-1,j=-1,c=0;
 for(int a=0;a<5;a++)for(int b=a+1;b<5;b++)if(s.s[a][b]==m){i=a;j=b;}
 V P=p[i]+p[j],a=P.unit(),v=p[i];a.e=0;
 V para=a*v.dot3(a),perp=v-para,w=a.cross(v);perp.e=0;
 for(int u=0;u<4;u+=(i>=2?1:2)){
   if(u){
     p[i]=para+(u==1?w:u==2?perp*(-1):w*(-1));p[i].e=v.e;p[j]=P-p[i];
     s.fill(p,5);bool ok=true;
     for(int l=0;l<5;l++)if(l!=i&&l!=j)for(int k:{i,j})if(s.s[k][l]<m)ok=false;
     if(!ok)continue;
   }
   int mask=0;Est y=fold(p,mask);
   memcpy(legs+20*c,p.data(),sizeof(p));weights[c*2]=y.old+y.ct;weights[c*2+1]=real;c++;
 }
 return c;
}
