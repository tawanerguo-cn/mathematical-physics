// Signed h=1 windows in logit z. Double precision uses the same cubic
// interpolation as v6ab on a finer grid. Extended precision uses direct
// evaluation, including in replays with a quadruple-precision kernel.
struct Win {
 Real v[9]={};
 Win operator+(const Win& y)const{Win z;for(int j=0;j<9;++j)z.v[j]=v[j]+y.v[j];return z;}
 Win operator*(Real w)const{Win z;for(int j=0;j<9;++j)z.v[j]=v[j]*w;return z;}
 void add(Real a,Real b,Real weight);
};
static constexpr Real centers[]={.01L,.05L,.1L,.25L,.50L,.75L,.90L,.95L,.99L};
static constexpr int TGRID=2048,NEDGE=TGRID*17;
#if !EXTENDED
static Win wnd[2*NEDGE+4];
#endif
static Real wc[9],wv[9];
static void initialize(){
 static bool ready=false;if(ready)return;ready=true;
 for(int j=0;j<9;j++){
   Real z=centers[j];
   wc[j]=log(z/(1-z));wv[j]=1/(8*z*(1-z)*sqrt(2*acos(Real(-1))));
 }
#if !EXTENDED
 for(int n=-NEDGE-1;n<=NEDGE+2;n++)for(int j=0;j<9;j++){
   Real u=Real(n)/TGRID-wc[j],v=u*u;
   wnd[n+NEDGE+1].v[j]=exp(-v/2)*((v-10)*v+15)*wv[j];
 }
#endif
}
inline void Win::add(Real a,Real b,Real weight){
 if(!(a>0&&b>0))return;
 Real x=log(a/b);
 if(!(fabs(x)<17))return;
#if EXTENDED
 for(int j=0;j<9;j++){
   Real r=x-wc[j],t=r*r;
   v[j]+=weight*exp(-t/2)*((t-10)*t+15)*wv[j];
 }
#else
 x*=TGRID;
 int t=floor(x);Real u=x-t,A=-u*(u-1)*(u-2)/6,B=(u+1)*(u-1)*(u-2)/2,
      C=-(u+1)*u*(u-2)/2,D=(u+1)*u*(u-1)/6;
 auto*g=wnd+t+NEDGE;
 for(int j=0;j<9;j++)v[j]+=weight*(A*g[0].v[j]+B*g[1].v[j]+C*g[2].v[j]+D*g[3].v[j]);
#endif
}
static Win wx;
static void angular(int n,const V*p,Real weight){
 V d[5];for(int i=0;i<n;++i)d[i]=p[i]*(1/p[i].e);
 for(int i=1;i<n;++i)for(int j=0;j<i;j++)
  wx.add((d[i]-d[j]).norm2(),(d[i]+d[j]).norm2(),weight*2*p[i].e*p[j].e);
}
static Win at_three(Real a,Real b){
 Real c=1-a-b;
 Win w;
 if(!(a>0&&b>0&&c>0))return w;
 w.add(a,b*c,(a+b)*(a+c)/2);
 w.add(b,a*c,(a+b)*(b+c)/2);
 w.add(c,a*b,(a+c)*(b+c)/2);
 return w*((a+b)*(a+c)*(b+c)/(2*a*b*c));
}
