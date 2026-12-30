// Alternative local-series evaluation of the exact weight-five formula.
// Use GMP real arithmetic for both components, keep the pole polynomials
// factored, and contract each log solution with rational moments once.
#include <gmp.h>
#include <iostream>
#include <string>
#include <vector>
#include <map>
#include <algorithm>
#include <cassert>
#include <ctime>
using namespace std;
struct F{
 mpf_t q;
 F(){mpf_init(q);}
 F(long v){mpf_init_set_si(q,v);}
 F(const F& a){mpf_init_set(q,a.q);}
 F(F&& a)noexcept{mpf_init(q);mpf_swap(q,a.q);}
 ~F(){mpf_clear(q);}
 F& operator=(const F& a){mpf_set(q,a.q);return *this;}
 F& operator=(F&& a)noexcept{mpf_swap(q,a.q);return *this;}
 void read(){
   string a;cin>>a;auto p=a.find('/');
   if(p==string::npos){int r=mpf_set_str(q,a.c_str(),10);assert(!r);}
   else{F d;int r=mpf_set_str(q,a.substr(0,p).c_str(),10);assert(!r);
     r=mpf_set_str(d.q,a.substr(p+1).c_str(),10);assert(!r);mpf_div(q,q,d.q);}
 }
 void print(int n)const{mpf_out_str(stdout,10,n,q);}
};
struct Z{
 F a,b;
 Z(){}
 explicit Z(int x):a(x){}
 void read(){a.read();b.read();}
 void add(const Z& v){mpf_add(a.q,a.q,v.a.q);mpf_add(b.q,b.q,v.b.q);}
 void sub(const Z& v){mpf_sub(a.q,a.q,v.a.q);mpf_sub(b.q,b.q,v.b.q);}
 void divi(int k){mpf_div_ui(a.q,a.q,k);mpf_div_ui(b.q,b.q,k);}
 void neg(){mpf_neg(a.q,a.q);mpf_neg(b.q,b.q);}
 void lin(const Z& u,int k){
   if(k==1){add(u);return;}if(k==-1){sub(u);return;}if(!k)return;
   static F tmp;
   if(k>0){
     mpf_mul_ui(tmp.q,u.a.q,k);mpf_add(a.q,a.q,tmp.q);
     mpf_mul_ui(tmp.q,u.b.q,k);mpf_add(b.q,b.q,tmp.q);
   }else{
     mpf_mul_ui(tmp.q,u.a.q,-k);mpf_sub(a.q,a.q,tmp.q);
     mpf_mul_ui(tmp.q,u.b.q,-k);mpf_sub(b.q,b.q,tmp.q);
   }
 }
 void muladd(const Z& u,const F& v){
   static F p;
   mpf_mul(p.q,u.a.q,v.q);mpf_add(a.q,a.q,p.q);
   mpf_mul(p.q,u.b.q,v.q);mpf_add(b.q,b.q,p.q);
 }
 void muladd(const Z& u,const Z& v){
   static F p;
   mpf_mul(p.q,u.a.q,v.a.q);mpf_add(a.q,a.q,p.q);
   mpf_mul(p.q,u.b.q,v.b.q);mpf_sub(a.q,a.q,p.q);
   mpf_mul(p.q,u.a.q,v.b.q);mpf_add(b.q,b.q,p.q);
   mpf_mul(p.q,u.b.q,v.a.q);mpf_add(b.q,b.q,p.q);
 }
 Z inv()const{
   F r,s;Z v;
   mpf_mul(r.q,a.q,a.q);mpf_mul(s.q,b.q,b.q);mpf_add(r.q,r.q,s.q);
   assert(mpf_sgn(r.q)!=0);mpf_div(v.a.q,a.q,r.q);mpf_div(v.b.q,b.q,r.q);mpf_neg(v.b.q,v.b.q);
   return v;
 }
};
using Seq=vector<Z>;
using Poly=vector<F>;
Seq mul(const Seq& a,const Seq& b,int n){
 Seq r(min(n,int(a.size()+b.size()-1)));
 for(int i=0;i<int(a.size())&&i<n;i++)for(int j=0;j<int(b.size())&&j+i<n;j++)r[i+j].muladd(a[i],b[j]);
 return r;
}
Seq inverse(const Seq& p,const Z& w,int n){
 Z a=p[0].inv();Seq q(n);q[0].muladd(w,a);
 for(int i=1;i<n;i++){
   Z r;for(int j=1;j<=i&&j<int(p.size());j++)r.muladd(p[j],q[i-j]);
   q[i].muladd(r,a);q[i].neg();
 }
 return q;
}
Poly readpoly(){int n;cin>>n;Poly p(n);for(F& f:p)f.read();return p;}
struct Den{Poly p;int ord;};
struct Entry{int i,m;Poly rate,edge;};
struct Link{int id,w;};
struct Input{int parent,p;};
int N,states,out,deg;
vector<Den> D;
vector<Entry> rates;
vector<Input> inputs;
vector<vector<Link>> M;
vector<int> order;
struct Kernel{Z c1,c2;int deg=0;bool pole=false;};
void runstep(Seq& values,Z a,Z b,int final){
 Z d=b;d.sub(a);int logs=final?5:1;
 Seq denom{Z(1)},L{Z(1)};int e=0;vector<Kernel> K;
 for(const auto& s:D){
   Seq p(1);p[0].a=s.p.back();
   for(int i=int(s.p.size())-2;i>=0;i--){
     p=mul(p,{a,d},3);mpf_add(p[0].a.q,p[0].a.q,s.p[i].q);
   }
   Kernel k;
   if(final&&mpf_sgn(p[0].a.q)==0&&mpf_sgn(p[0].b.q)==0){
     assert(p.size()==2);p.erase(p.begin());k.pole=true;e=s.ord-1;
   }else{
     k.deg=int(p.size())-1;
     assert(k.deg>=1&&k.deg<=2);
     Z r=p[0].inv();k.c1.muladd(p[1],r);if(k.deg==2)k.c2.muladd(p[2],r);
   }
   K.push_back(k);
   if(out)denom=mul(denom,p,N);
   if(out&&final)for(int h=1;h<s.ord;h++)L=mul(L,p,N);
 }
 if(out)assert(int(denom.size())==deg+1-final);
 vector<Seq> Phi(states),cache(inputs.size());
 auto chain=[&](int id)->const Seq&{
   auto &g=cache[id];if(!g.empty())return g;
   const auto& in=inputs[id];const auto& k=K[in.p];const Seq& f=Phi[in.parent];
   if(k.pole)return f;
   g.resize(f.size());
   for(int j=0;j<logs*N;j+=N)for(int n=j+1;n<j+N;n++){
     Z r=f[n-1];r.sub(g[n-1]);g[n].muladd(k.c1,r);
     if(k.deg==2&&n>=j+2){Z w=f[n-2];w.add(f[n-2]);w.sub(g[n-2]);g[n].muladd(k.c2,w);}
   }
   return g;
 };
 for(int i:order){
   auto& f=Phi[i];f.resize(logs*N);
   for(const auto& u:M[i]){
     const Seq& g=chain(u.id);
     for(int n=0;n<logs*N;++n)f[n].lin(g[n],u.w);
   }
   for(int j=logs-1;j>=0;j--){
     if(j+1<logs){
       f[(j+1)*N]=f[j*N];f[(j+1)*N].divi(2*(j+1));
     }
     for(int n=1;n<N;n++){
       auto& w=f[j*N+n];
       if(j+1<logs)w.lin(f[(j+1)*N+n],-2*(j+1));
       w.divi(2*n);
     }
   }
   f[0]=values[i];
   for(int n=1;n<N;n++)if(final==1)f[0].sub(f[n]);else values[i].add(f[n]);
   if(!out&&final==1)values[i]=f[0];
 }
 if(!out)return;
 cache.clear();
 // Antiderivative moments. At the endpoint the integral runs from x=1 to
 // x=0, hence minus the finite part of x^(n-1) log(x)^j on [0,1].
 vector<F> weights(N*logs);
 for(int n=0;n<N;n++){
   if(final&&n==0)continue;
   F q(final?-1:1);int base=final?n:n+1;
   mpf_div_ui(q.q,q.q,base);weights[n]=q;
   for(int j=1;j<logs;j++){
     mpf_mul_ui(q.q,q.q,j);mpf_neg(q.q,q.q);mpf_div_ui(q.q,q.q,base);weights[j*N+n]=q;
   }
 }
 vector<Seq> moments(states,Seq(deg));Seq r=inverse(denom,d,N);
 for(int l=0;l<deg;l++){
   Seq w(N*logs);
   for(int j=0;j<logs;j++)for(int n=0;n<N;n++)
     for(int k=0;k+n<N;k++)w[j*N+n].muladd(r[k],weights[j*N+n+k]);
   for(int i=0;i<states;i++)for(int m=0;m<N*logs;m++)moments[i][l].muladd(Phi[i][m],w[m]);
   r=mul(r,{a,d},N);
 }
 for(const auto& row:rates){
   Z& z=values[states+row.m];
   for(int i=0;i<int(row.rate.size());i++)z.muladd(moments[row.i][i],row.rate[i]);
 }
 if(final){
   int size=0;for(const auto& row:rates)size=max(size,int(row.edge.size()));
   Seq w=inverse(L,Z(1),e+1);vector<Seq> m(states,Seq(size));
   for(int l=0;l<size;l++){
     for(int i=0;i<states;i++)for(int k=0;k<=e;k++)m[i][l].muladd(w[e-k],Phi[i][k]);
     w=mul(w,{a,d},e+1);
   }
   for(const auto& row:rates){
     Z& z=values[states+row.m];
     for(int l=0;l<int(row.edge.size());l++)z.muladd(m[row.i][l],row.edge[l]);
   }
 }
}
int main(){
 int bits,nd,links,nrates;
 cin>>bits>>N>>states>>out>>deg>>nd>>links>>nrates;
 mpf_set_default_prec(bits);
 for(int i=0;i<nd;i++){int n;cin>>n;D.push_back({readpoly(),n});}
 M.resize(states);map<pair<int,int>,int> idx;
 for(int i=0;i<links;i++){
   int k,p,j,w;cin>>k>>p>>j>>w;
   int id=idx.emplace(make_pair(p,j),int(inputs.size())).first->second;
   if(id==int(inputs.size()))inputs.push_back({p,j});
   M[k].push_back({id,w});
 }
 for(int i=0;i<nrates;i++){
   int v,j;cin>>v>>j;Poly r=readpoly(),a=readpoly();
   rates.push_back({v,j,move(r),move(a)});
 }
 for(int i=0;i<states;i++){int v;cin>>v;order.push_back(v);}
 Seq initial(states+out);for(int i=0;i<states;i++)initial[i].read();
 for(int side=0;side<(out?2:1);side++){
   Seq v=initial;int steps;cin>>steps;assert(steps>0);
   for(int i=0;i<steps;i++){
     Z a,b;a.read();b.read();assert(cin);
     runstep(v,a,b,(!out&&!i)?2:(i+1==steps));
   }
   for(int i=0;i<(out?out:states);i++){
     v[(out?states:0)+i].a.print(bits/4);putchar(' ');v[(out?states:0)+i].b.print(bits/4);putchar('\n');
   }
 }
}
