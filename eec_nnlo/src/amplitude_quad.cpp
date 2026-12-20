// Evaluate the fixed-letter GPL matrix polynomial in GNU binary128 arithmetic.
#include <quadmath.h>
#include <iostream>
#include <vector>
#include <string>
#include <array>
#include <algorithm>
#include <cassert>
#include <stdexcept>
using namespace std;
using R=__float128;
struct Z {
 R x=0,y=0;
 Z(R a=0,R b=0):x(a),y(b){}
 Z operator+(const Z b)const{return {x+b.x,y+b.y};}
 Z operator-(const Z b)const{return {x-b.x,y-b.y};}
 Z operator*(const Z b)const{return {x*b.x-y*b.y,x*b.y+y*b.x};}
 Z operator*(R b)const{return {x*b,y*b};}
 Z operator/(const Z b)const{R d=b.x*b.x+b.y*b.y;return {(x*b.x+y*b.y)/d,(y*b.x-x*b.y)/d};}
 Z conj()const{return {x,-y};}
 bool zero()const{return x==0 && y==0;}
 void add(Z b,int c=1){
    if(c==1){x+=b.x;y+=b.y;}
    else if(c==-1){x-=b.x;y-=b.y;}
    else{x+=b.x*c;y+=b.y*c;}
 }
};
using V=vector<Z>;
using Edge=array<int,4>;
using Edges=vector<Edge>;
int getint(){int i;cin>>i;return i;}
R real(){string s;cin>>s;return strtoflt128(s.c_str(),nullptr);}
string writeq(R v){char buf[128];quadmath_snprintf(buf,sizeof buf,"%.34Qg",v);return buf;}
Edges edges(){Edges E(getint());for(auto&r:E)for(int&i:r)i=getint();return E;}
int N;
V advance(V v,R t,R target,const V &poles,const Edges &A){
 size_t d=v.size(),k=0;
 for(auto e:A)k=max(k,size_t(e[1]+1));
 while(t!=target){
    R dt=target-t;
    for(Z p:poles){
        R r=sqrtq((p.x-t)*(p.x-t)+p.y*p.y)/2;
        dt=copysignq(fminq(r,fabsq(dt)),dt);
    }
    if(!dt||t+dt==t)throw runtime_error("step failed");
    V h(k*5),cur=v;
    Z ratios[5];
    for(int j=0;j<5;j++)ratios[j]=Z(dt)/(poles[j]-Z(t));
    for(int n=1;n<=N;n++){
        for(size_t i=0;i<k;i++)for(int b=0;b<5;b++){
            size_t j=5*i+b;
            if(!h[j].zero()||!cur[i].zero())h[j]=(h[j]+cur[i])*ratios[b];
        }
        fill(cur.begin(),cur.end(),Z());
        for(auto [i,j,b,c]:A)cur[i].add(h[5*j+b],-c);
        R a=R(1)/n;
        for(size_t i=0;i<d;i++){cur[i]=cur[i]*a;v[i].add(cur[i]);}
    }
    t+=dt;
 }
 return v;
}
V base(R u,const Edges&A){
 R t=R(1)/2,T=(1+u*u)/2,q=(1-u*u)/(2*u);
 V p={0,1,T*T/(u*u),Z(1,q),Z(1,-q)};
 V v(3125),cur(3125),g(3125);
 v[0]=cur[0]=1;
 Z ratio[5];
 for(int b=1;b<5;b++)ratio[b]=Z(t)/p[b];
 for(int n=1;n<=N;n++){
    R inv=R(1)/n;
    for(auto [i,j,k,c]:A)if(k)g[i]=(g[i]+cur[j])*ratio[k];
    cur[0]=0;
    for(auto [i,j,k,c]:A){
       cur[i]=k?g[i]*(-inv):cur[j]*inv;
       v[i].add(cur[i]);
    }
 }
 return advance(v,t,T,p,A);
}
struct Rat{
 int a,b,c,d;
 R scale;
 vector<R> re,im;
 void read(){
    a=getint();b=getint();c=getint();d=getint();scale=real();
    for(auto p:{&re,&im}){p->resize(getint());for(auto&x:*p)x=real();}
 }
 Z operator()(R u)const{
    auto poly=[&](const vector<R>&p){
        R y=0;for(auto j=p.rbegin();j!=p.rend();j++)y=y*u+*j;return y;
    };
    R q=scale;
    auto mul=[&](int n,R x){for(int i=0;i<n;i++)q*=x;};
    mul(a,u);mul(b,u-1);mul(c,u+1);mul(d,1+u*u);
    return Z(poly(re)/q,poly(im)/q);
 }
};
struct Param{
 Edges A,B;
 array<Edges,4> coeff;
 void read(){A=edges();B=edges();for(auto&r:coeff)r=edges();}
 Z contract(const V &F,const V &W,const V &values,R pi2,R z3)const{
    int d=F.size();
    array<V,5> Q;
    for(auto &v:Q)v.resize(d);
    for(int k=0;k<4;k++)for(auto [i,e,f,j]:coeff[k]){
        R m=1;
        for(int h=0;h<e;h++)m*=pi2;
        for(int h=0;h<f;h++)m*=z3;
        Q[k][i].add(values[j]*m);
    }
    Z ans;
    for(int i=0;i<d;i++){
       ans.add(Q[0][i]*F[i]);
       Q[4][i]=Q[3][i].conj();
    }
    V vec=F;
    for(int l=1,h=1;l<=5;l++,h*=5){
       V next(l==5?0:h*5*d);
       for(int row=0;row<h;row++){
          Z dots[4];
          const Z* cur=vec.data()+row*d;
          for(int i=0;i<d;i++)if(!cur[i].zero())
             for(int k=0;k<4;k++)if(!Q[k+1][i].zero())dots[k].add(cur[i]*Q[k+1][i]);
          for(int k=0;k<4;k++)ans.add(dots[k]*W[h+4*row+k],l%2?1:-1);
          if(l<5)for(auto [i,j,k,c]:A)if(!cur[j].zero())next[(5*row+k)*d+i].add(cur[j],c);
       }
       vec.swap(next);
    }
    return ans;
 }
};
struct Channel{
 string name;
 V initial;
 vector<Param> perms;
 void read(){
    cin>>name;
    initial.resize(getint());for(auto&x:initial)x=real();
    perms.resize(getint());for(auto&p:perms)p.read();
 }
};
int main(){
 ios::sync_with_stdio(false);
 cin.exceptions(ios::failbit|ios::badbit);
 N=getint();
 R pi2=real(),z3=real(),u0=1/sqrtq(3);
 Edges a=edges(),b=edges();
 vector<Rat> Rf(getint());for(auto&r:Rf)r.read();
 vector<Channel> channels(getint());for(auto &c:channels)c.read();
 V p={0,1,-1,Z(0,1),Z(0,-1)},init=base(u0,a);
 int count=getint();
 while(count--){
    string s;cin>>s;
    R z=strtoflt128(s.c_str(),nullptr),u=sqrtq(z)/(1+sqrtq(1-z));
    V W=advance(init,u0,u,p,b),values;
    for(auto&r:Rf)values.push_back(r(u));
    cout<<s;
    for(auto&c:channels){
        Z result;
        for(auto&param:c.perms){
           V F=advance(c.initial,u0,u,p,param.B);
           result.add(param.contract(F,W,values,pi2,z3));
        }
        cout<<" "<<c.name<<" "<<writeq(result.x)<<" "<<writeq(result.y);
    }
    cout<<endl;
 }
}
