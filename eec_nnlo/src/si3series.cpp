// Analytic coefficient functions on three closed cells. The variables A,B stand for log(a),log(b).
#define main si3previous_main
#include "si3angle.cpp"
#undef main
struct Poly{
 R c[4][4]={};
 Poly(R x=0){c[0][0]=x;}
 Poly operator-()const{
   Poly t;for(int i=0;i<4;++i)for(int j=0;j+i<4;++j)t.c[i][j]=-c[i][j];return t;
 }
};
Poly operator+(const Poly&x,const Poly&y){
 Poly t;for(int i=0;i<4;++i)for(int j=0;j+i<4;++j)t.c[i][j]=x.c[i][j]+y.c[i][j];return t;
}
Poly operator-(const Poly&x,const Poly&y){return x+(-y);}
Poly operator*(const Poly&x,const Poly&y){
 Poly t;
 for(int i=0;i<4;++i)for(int j=0;i+j<4;++j)if(x.c[i][j])
 for(int k=0;k<4;++k)for(int l=0;k+l<4;++l)if(y.c[k][l]){
  assert(i+j+k+l<4); t.c[i+k][j+l]+=x.c[i][j]*y.c[k][l];}
 return t;
}
Poly operator/(const Poly&x,R y){return x*(1/y);}
Poly li(R x,Poly lnx,bool reflect){
 return reflect?pi2/6-Li(1-x)-lnx*log1pq(-x):Poly(Li(x));
}
Poly series(R a,R b,int sector){
 R z=zi,k=1/(1+sqrtq(1-z));
 R p=k*a*(sector==2?b:1),q=(1-p)/(1-z*p),m=z*p*q;
 R r=sector==0?b/2:1-a*(sector==1?b:1)/2;
 R y=r*q,x=r*p,u=1-x,t=1-y,s=r*r*m,v=(1-r)*(1-m*r),w=1-m;
 R D[7]={x,y,z,z-1,x*z-1,y*z-1,r*r*w*w};
 Poly A,B;A.c[1][0]=1;B.c[0][1]=1;
 Poly lp=A+logq(k)+(sector==2?B:Poly(0)),lq=logq(q),lm=lp+lq+logq(z);
 Poly lr=sector==0?B-logq(2):Poly(logq(r)),l1=sector==0?Poly(log1pq(-r)):A-logq(2)+(sector==1?B:Poly(0));
 R l2=log1pq(-m*r);
 Poly lt=sector?A+logq(t/a):Poly(logq(t)),lu=logq(u),ls=lm+2*lr,lv=l1+l2;
 Poly Lvt=li(v/t,lv-lt,sector==1),Lvu=li(v/u,lv-lu,sector!=0),Ltu=li(v/(t*u),lv-lt-lu,sector==1);
 Poly Lt=-li(t,lt,sector!=0)-lt*lt/2,Lu=Li(1/u);
 Poly Be=-Lvt-Lvu-Lt-Lu+Ltu-(lt-lu)*(lt-lu)/2;
 Poly Bt=-Lvt-Lt-(ls-lt)*(ls-lt)/2+(ls-lv)*ls/2;
 Poly Bu=-Lvu-Lu-(ls-lu)*(ls-lu)/2+(ls-lv)*ls/2;
 Poly G1=sector?Poly(pi2/6-Li(r)):lr*l1+Li(1-r);
 Poly Gm=lr*l2+Li(1-m*r);
 Poly I=-(2*(G1-Gm)+lm*(l1-l2))/(r*w);
 Poly V[]={1,lv,ls,lt,lu,Be,Bt,Bu,I};
 Poly h=lm*(1+m*r)/(2*r*w*(1-m*r));
 Poly dt=sector==1?Poly(log1pq(-(1-r)*(1-p)/t)):lp+log1pq(-z*y)-lt;
 Poly C[]={1,log1pq(z*v/(1-z))/v,dt/v+h,log1pq(-(1-r)*(1-q)/u)/v+h,-lm/(r*w)};
 Poly sum;
 for(int i=0;i<9;++i)for(int j=0;j<5;++j)sum=sum+V[i]*C[j]*M[i][j].eval(x,y,D);
 R J=(sector?a:1)*k/2*pw(r,5)*pw(p*q,2)*w/(1-z*p);
 return sum*J;
}
int main(int argc,char **argv){
 ifstream f(argv[1]);zi=sread();
 for(auto&row:M)for(auto&t:row)t.read(f);
 assert(f);
 int n;cin>>n;
 if(!n){
  R a=sread(),b=sread(),z=zi,k=1/(1+sqrtq(1-z));
  for(int sector=0;sector<3;++sector){
   Poly X=series(a,b,sector);
   R sum=0;
   for(int i=0;i<4;++i)for(int j=0;j+i<4;++j)sum+=X.c[i][j]*pw(logq(a),i)*pw(logq(b),j);
   R p=k*a*(sector==2?b:1),q=(1-p)/(1-z*p),m=z*p*q;
   R r=sector==0?b/2:1-a*(sector==1?b:1)/2;
   R J=(sector?a:1)*k/2*pw(r,5)*pw(p*q,2)*(1-m)/(1-z*p);
   show(sum);show(J*sample(p,r));
  }
  return 0;
 }
 vector<R>x(n),weights(4*n);
 for(int i=0;i<n;++i){x[i]=sread();for(int k=0;k<4;++k)weights[4*i+k]=sread();}
 R val[3]={};
 for(int l=0;l<n;++l)for(int m=0;m<n;++m)for(int e=0;e<3;++e){
  Poly a=series(x[l],x[m],e);
  for(int i=0;i<4;++i)for(int j=0;j+i<4;++j)val[e]+=a.c[i][j]*weights[4*l+i]*weights[4*m+j];
 }
 for(R r:val)show(r);
 show(val[0]+val[1]+val[2]);
}
