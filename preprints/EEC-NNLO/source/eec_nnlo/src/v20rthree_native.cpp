/* Exact partial fraction transport. All arithmetic on input coefficients is
   FLINT fmpz using shared (order-dependent) denominators. No float arithmetic.
   Single-threaded. Called from v20rthree_native.py via the C ABI. */
#include <cstdint>
#include <stdexcept>
#include <sstream>
#include <string>
#include <array>
#include <vector>
#include <cstring>
#include <memory>
#include <algorithm>
#include <unordered_map>
using namespace std;
using Z=int64_t;
extern "C" {
void fmpz_init(Z*);
void fmpz_clear(Z*);
int fmpz_set_str(Z*,const char*,int);
char *fmpz_get_str(char*,int,const Z*);
void fmpz_set_si(Z*,Z);
void fmpz_set(Z*,const Z*);
void fmpz_addmul_si(Z*,const Z*,Z);
void fmpz_addmul(Z*,const Z*,const Z*);
void fmpz_submul(Z*,const Z*,const Z*);
void fmpz_add(Z*,const Z*,const Z*);
void fmpz_sub(Z*,const Z*,const Z*);
void fmpz_mul_si(Z*,const Z*,Z);
void fmpz_mul(Z*,const Z*,const Z*);
void fmpz_divexact(Z*,const Z*,const Z*);
void fmpz_lcm(Z*,const Z*,const Z*);
void fmpz_zero(Z*);
size_t fmpz_sizeinbase(const Z*,int);
int fmpz_is_zero(const Z*);
}
static void require(bool x,const char*msg) { if(!x)throw runtime_error(msg); }
struct Row{
 vector<Z> a;
 explicit Row(size_t n=0):a(n){for(Z&x:a)fmpz_init(&x);}
 Row(Row&&)=default;
 Row(const Row&)=delete;
 ~Row(){for(Z&x:a)fmpz_clear(&x);}
 void clear(){for(Z&x:a)fmpz_zero(&x);}
};
static inline void add(Z&r,const Z&x,Z c) {
 if(c==1)fmpz_add(&r,&r,&x);
 else if(c==-1)fmpz_sub(&r,&r,&x);
 else if(c)fmpz_addmul_si(&r,&x,c);
}
struct Scalar {
 Z small=0;
 unique_ptr<Row> big;
 void read(istream&s){
  string t;s>>t;
  if(t.size()<19){small=stoll(t);return;}
  big=make_unique<Row>(1);
  require(!fmpz_set_str(&big->a[0],t.c_str(),10),"transition coefficient");
 }
 explicit operator bool()const{return small!=0||bool(big);}
 void mul(Z&r,const Z&x)const{
  if(big)fmpz_mul(&r,&x,&big->a[0]);else fmpz_mul_si(&r,&x,small);
 }
 void accumulate(Z&r,const Z&x,bool minus=false)const{
  if(!big){add(r,x,minus?-small:small);return;}
  if(minus)fmpz_submul(&r,&x,&big->a[0]);else fmpz_addmul(&r,&x,&big->a[0]);
 }
};
struct Key {
 array<int16_t,20> x{};
 bool operator==(const Key& k) const {return x==k.x;}
 Key operator+(const Key& k)const{
  Key q;
  for(int i=0;i<20;i++){int v=x[i]+k.x[i];require(v>=-30000&&v<=30000,"key overflow");q.x[i]=v;}
  return q;
 }
};
struct KeyHash{
 size_t operator()(const Key&k)const{
  uint64_t z=0x123456789abcdefULL,w;
  for(int i=0;i<20;i+=4){memcpy(&w,&k.x[i],8);z=(z^w)*0x9e3779b97f4a7c15ULL;}
  return z^(z>>32);
 }
};
using Tab=unordered_map<Key,Row,KeyHash>;
struct Entry{int i,j;Scalar x;};
struct Shift{int id;Scalar fac;Key inc;};
struct Move{int dest,b; Key inc; vector<Entry> M;};
struct Plan{Scalar pref; vector<Entry> W;vector<Move> rules;};
struct Collapse{int j; Key a,b;};
struct Solver{
 int nt,nrule,ninput,levels,nc,k,l,m,nb,ns,nout;
 Scalar H;
 vector<vector<Shift>> initial;
 vector<Plan> plans;
 vector<Collapse> folds;
 vector<Tab> tasks;
 Row den=Row(1);
 int64_t allocated=0,peak=0;
 static string number(const Z&x) {
  if(fmpz_is_zero(&x))return "0";
  char buf[4096];
  require(fmpz_sizeinbase(&x,10)<4092,"decimal overflow");
  return fmpz_get_str(buf,10,&x);
 }
 Key readkey(istream&s){
  Key y;
  for(int i=0;i<m;i++){int t;s>>t;require(t>=-30000&&t<=30000,"key range");y.x[i]=int16_t(t);}
  return y;
 }
 vector<Entry> readmatrix(istream&s,int cols){
  int n;s>>n;require(n>=0&&n<=k*cols,"sparse length");
  vector<Entry>a(n);
  for(auto&e:a){
   s>>e.i>>e.j;e.x.read(s);
   require(e.i>=0&&e.i<k&&e.j>=0&&e.j<cols,"matrix coordinate");
  }
  return a;
 }
 Row& get(int t,const Key&key){
  require(t>=0&&t<=nt,"bad label");
  int width=t==nt?nout:ns;
  auto e=tasks[t].try_emplace(key,width);
  if(e.second){
   allocated+=width;
   peak=max(peak,allocated);
   require(allocated<=7800000,"native dense");
  }
  return e.first->second;
 }
 void header(istream&s){
  s>>levels>>nc>>k>>l>>m>>nt>>nrule>>ninput;H.read(s);
  require(levels>0&&levels<=9&&nc>0&&nc<=8&&k>0&&l>0&&m>=0&&m<=20,"invalid dimensions");
  require(nt>0&&nt<1000&&nrule>=0&&ninput>=0&&H,"invalid counts");
  nb=levels*nc; ns=nb*k;nout=nb*l;
  tasks.resize(nt+1);plans.resize(nt);initial.resize(nrule);
  for(auto&r:initial){
   int p;s>>p;require(p>=0&&p<100000,"rule count");r.resize(p);
   for(auto&t:r){s>>t.id;t.fac.read(s);t.inc=readkey(s);}
  }
  for(int t=0;t<nt;t++){
   auto&P=plans[t];
   int p;P.pref.read(s);s>>p;require(p>=0&&p<50000,"plan count");
   P.W=readmatrix(s,k);
   P.rules.resize(p);
   for(auto&r:P.rules){
    s>>r.dest>>r.b;require(r.dest>t&&r.dest<=nt&&r.b>=0&&r.b<levels,"plan order");
    r.inc=readkey(s);
    r.M=readmatrix(s,r.dest==nt?l:k);
   }
  }
  int count;s>>count;require(count>=0&&count<30,"fold count");
  folds.resize(count);
  for(auto&r:folds){
   s>>r.j;r.a=readkey(s);r.b=readkey(s);
   require(r.j>=0&&r.j<m&&r.a.x[r.j]==-1&&r.b.x[r.j]==-1,"fold degree");
  }
  require(bool(s),"header parse");
 }
 void input(istream&s){
  streampos begin=s.tellg();
  Row temp(ns+3);auto& a=temp.a;
  fmpz_set_si(&den.a[0],1);
  string token;
  for(int step=0;step<2;step++){
   if(step){s.clear();s.seekg(begin);}
   for(int i=0;i<ninput;i++){
    int p;s>>p;require(p>=0&&p<nrule,"bad rule");
    Key y=readkey(s);
    for(int j=0;j<ns;j++){
     s>>token;require(bool(s),"input parse");
     auto pos=token.find('/');
     if(!step){
      if(pos!=string::npos){
       require(!fmpz_set_str(&a[ns],token.c_str()+pos+1,10),"denominator parse");
       fmpz_lcm(&den.a[0],&den.a[0],&a[ns]);
      }
     }else{
      if(token=="0"){fmpz_zero(&a[j]);continue;}
      if(pos!=string::npos){
       require(!fmpz_set_str(&a[ns],token.c_str()+pos+1,10),"denominator parse");
       fmpz_divexact(&a[ns+1],&den.a[0],&a[ns]);
       token.resize(pos);
      }
      require(!fmpz_set_str(&a[ns+2],token.c_str(),10),"numerator parse");
      fmpz_mul(&a[j],&a[ns+2],pos==string::npos?&den.a[0]:&a[ns+1]);
      for(int h=0;h<j/(nc*k);h++)H.mul(a[j],a[j]);
     }
    }
    if(step)for(const auto&r:initial[p]){
     auto&v=get(r.id,y+r.inc).a;
     for(int j=0;j<ns;j++)if(!fmpz_is_zero(&a[j]))r.fac.accumulate(v[j],a[j]);
    }
   }
  }
 }
 void solve(){
  Row G(ns),scratch(1);
  for(int t=0;t<nt;t++){
   const auto&P=plans[t];
   auto&task=tasks[t];
   for(auto it=task.begin();it!=task.end();){
    const auto&r=*it;const auto&Y=r.second.a;
    const bool shift=bool(P.pref);
    if(shift){
     auto&g=G.a;
     for(int h=nc;h<nb;h++){
      int i=h*k,j=(h-nc)*k;
      for(int z=0;z<k;z++)fmpz_set(&g[i+z],&Y[j+z]);
      for(auto&e:P.W)if(!fmpz_is_zero(&g[j+e.i]))e.x.accumulate(g[i+e.j],g[j+e.i],true);
      for(int z=0;z<k;z++)P.pref.mul(g[i+z],g[i+z]);
     }
    }
    const auto&src=shift?G.a:Y;
    for(const auto&u:P.rules){
     int target=u.dest==nt?l:k;
     auto&X=get(u.dest,r.first+u.inc).a;
     for(int h=shift?nc:0;h<nb-u.b*nc;h++)for(auto&e:u.M){
      const auto&q=src[h*k+e.i];if(fmpz_is_zero(&q))continue;
      Z&v=X[(h+u.b*nc)*target+e.j];
      if(!u.b)e.x.accumulate(v,q);
      else{
       auto&tmp=scratch.a[0];H.mul(tmp,q);
       for(int j=1;j<u.b;j++)H.mul(tmp,tmp);
       e.x.accumulate(v,tmp);
      }
     }
    }
    allocated-=ns;
    it=task.erase(it);
   }
   task.rehash(0);
  }
 }
 void collapse(){
  auto&tab=tasks.back();
  for(auto&fold:folds){
   if(tab.size()<65)break;
   int lo=30000,hi=-30000;
   for(auto&kv:tab){
    int p=kv.first.x[fold.j];
    lo=min(lo,p);hi=max(hi,p);
   }
   for(int p=hi;p>lo;p--){
    Tab next;
    for(auto it=tab.begin();it!=tab.end();){
     if(it->first.x[fold.j]!=p){++it;continue;}
     auto at=it++;next.insert(tab.extract(at));
    }
    for(auto it=next.begin();it!=next.end();){
     const auto&v=it->second.a;
     if(!all_of(v.begin(),v.end(),[](const Z&x){return fmpz_is_zero(&x);} )){
      for(auto shift:{fold.a,fold.b}){
       auto&z=get(nt,it->first+shift).a;
       for(int i=0;i<nout;i++)if(!fmpz_is_zero(&v[i]))fmpz_add(&z[i],&z[i],&v[i]);
      }
     }
     allocated-=nout;
     it=next.erase(it);
    }
   }
  }
 }
 string result(){
  ostringstream s;
  s<<number(den.a[0])<<" "<<peak<<'\n';
  for(auto&kv:tasks.back()){
   const auto&y=kv.second.a;
   if(all_of(y.begin(),y.end(),[](const Z&x){return fmpz_is_zero(&x);} ))continue;
   for(int i=0;i<m;i++)s<<kv.first.x[i]<<' ';
   for(const auto&x:y)s<<number(x)<<' ';
   s<<'\n';
  }
  return s.str();
 }
};
static string out;
extern "C" __declspec(dllexport) void transport_free(){string().swap(out);}
extern "C" __declspec(dllexport) const char* transport(const char*src){
 try {
  istringstream s(src);
  Solver z;z.header(s);z.input(s);z.solve();z.collapse();out=z.result();
 }catch(const std::exception&e){out=string("error ")+e.what();}
 return out.c_str();
}
