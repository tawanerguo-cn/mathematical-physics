// Checked integer accumulator for the Schur expansion through n=4 (n=5 with -DV20RPAIR_N5).
// The complete rational Python reference has no order bound.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <iostream>
#include <functional>
#include <unordered_map>
#include <vector>
#include <stdexcept>
using namespace std;
#ifdef V20RPAIR_N5
using Z=__int128;
using UZ=unsigned __int128;
istream&operator>>(istream &f,Z&v){int64_t q=0;f>>q;v=q;return f;}
struct W{
    Z v;
    W(Z q):v(q){}
    W operator*(Z z)const {
        Z u;if(__builtin_mul_overflow(v,z,&u))throw overflow_error("128-bit product");
        return W(u);
    }
    W operator+(W z)const {
        Z u;if(__builtin_add_overflow(v,z.v,&u))throw overflow_error("128-bit sum");
        return W(u);
    }
    W&operator+=(W z){*this=*this+z;return *this;}
};
Z safe(W v){return v.v;}
constexpr int NMAX=5;
#else
using Z=int64_t;
using UZ=uint64_t;
using W=__int128;
Z safe(W v){
    if(v>INT64_MAX || v<INT64_MIN)throw overflow_error("integer coefficient");
    return Z(v);
}
constexpr int NMAX=4;
#endif
constexpr int M=8;
using Key=array<int8_t,30>;
using Powers=array<int,10>;
using Poly=array<Z,M>;
using Shift=array<int,3>;
using Masks=array<int,6>;
struct Hash {
    size_t operator()(const Key &k)const noexcept{
        uint64_t a,b,c,d; memcpy(&a,&k[0],8);memcpy(&b,&k[8],8);
        memcpy(&c,&k[16],8);memcpy(&d,&k[22],8);
        a*=0x9e3779b97f4a7c15ULL;b*=0xc6a4a7935bd1e995ULL;
        c*=0x165667919e3779f9ULL;d*=0x94d049bb133111ebULL;
        a=(a^(a>>32))+(c^(c>>30));b=(b^(b>>31))+(d^(d>>33));
        a=a*0x9e3779b97f4a7c15ULL+b*0x94d049bb133111ebULL;
        return a^(a>>29);
    }
};
Z fac[21];
Z choose(int a,int b){return fac[a]/fac[b]/fac[a-b];}
struct Corr {int i,l,j,t;Powers u;Poly val;};
const int lefts[]={0,0,1,0,1,2,0,1,2,3,0,0,1};
const int rights[]={1,2,2,3,3,3,4,4,4,4,1,2,2};
int n;bool direct=false;
vector<Corr> tab[5];
using Table=unordered_map<Key,Poly,Hash>;
struct Delta{
    Key ex{};
    int t1=0,t2=0,D3=0,D5=0,D6=0,D7=0,outer=0;
    Z weight=1;
};
static function<void()> emit_chunk;
struct Family{
    size_t delta_count=0;
    vector<int> E;
    Masks init{};
    vector<int> idi[13];
    unordered_map<uint64_t,vector<Delta>> lookup;
#ifdef V20RPAIR_SUPPORT
    // An uncovered chord must be differentiated exactly to zero.
    // Index by the tuple of those exponents before scanning a stencil.
    unordered_map<uint64_t,vector<int>> stencil[5];
    vector<int> absent;
    uint64_t restriction(const Powers&u)const{
        uint64_t v=0;
        for(int j:absent){
            if(u[j]<0||u[j]>=16)throw overflow_error("support index");
            v=(v<<4)|u[j];
        }
        return v;
    }
    const vector<int>*subselect(int level,const Powers&a,int q,int r,const Shift&sh){
        for(int j=0;j<3;j++)if(sh[j]&&idi[10+j].empty())return nullptr;
        if((q&&idi[1].empty())||(r&&idi[2].empty()))return nullptr;
        auto &B=stencil[level];
        if(B.empty()){
            for(int i=0;i<int(tab[level].size());i++)B[restriction(tab[level][i].u)].push_back(i);
        }
        auto it=B.find(restriction(a));
        return it==B.end()?nullptr:&it->second;
    }
#endif
    void setup(const Masks &e){
        E.clear();init={};lookup.clear();projected.clear();
        for(int v:e)if(v){
            if(E.empty() || E.back()!=v)E.push_back(v);
            init[E.size()-1]++;
            if(init[E.size()-1]>2)throw invalid_argument("repeated mask");
        }
        for(int i=0;i<13;i++){
            idi[i].clear();
            for(size_t j=0;j<E.size();j++){
                int f=E[j];
                if(((f<8)==(i<3)) && (f>>lefts[i]&1)&&(f>>rights[i]&1))idi[i].push_back(j);
            }
        }
#ifdef V20RPAIR_SUPPORT
        vector<int> missing;
        for(int i=0;i<10;i++)if(idi[i].empty())missing.push_back(i);
        if(missing!=absent){
            for(auto &s:stencil)s.clear();
            absent.swap(missing);
        }
#endif
    }
    const vector<Delta>& powers(Powers z,const Shift &sh){
        uint64_t k=0;
        for(int w:z){if(w<0||w>=16)throw overflow_error("shift slot");k=(k<<4)|w;}
        for(int w:sh)k=(k<<4)|w;
        if(NMAX==5 && (lookup.size()>50000||delta_count>120000)){lookup.clear();delta_count=0;}
        auto it=lookup.find(k);if(it!=lookup.end())return it->second;
        auto &L=lookup[k];
        using Pair=pair<Masks,Z>;
        vector<Pair>P{{init,1}};
        int s=z[3]+z[4]+z[5],t=z[6]+z[7]+z[8];
        for(int i=0;i<13;i++)for(int d=(i<10?z[i]:sh[i-10]);d;d--){
            vector<Pair> Q;
            for(auto p:P)for(int j:idi[i]){
                auto w=p.first;w[j]++;
                bool found=false;
                for(auto&v:Q)if(v.first==w){v.second+=p.second;found=true;break;}
                if(!found)Q.push_back({w,p.second});
            }
            P.swap(Q);
            if(P.empty())return L;
        }
        for(auto p:P){
            Delta x;
            x.weight=p.second;x.t1=s;x.t2=t;
            for(size_t j=0;j<E.size();j++){
                const int f=E[j],d=p.first[j];
                if(d<=0||d>21)throw overflow_error("mask power");
                if(f>=8){
                    if((f&24)==8)x.t1-=d;
                    if((f&24)==16)x.t2-=d;
                    x.ex[10+(f&7)+((f&24)==24?8:0)]-=d;
                    x.outer+=d;
                    x.weight=safe(W(x.weight)*fac[d-1]);
                }else{
                    if(f==3)x.D3=d;
                    if(f==5)x.D5=d;
                    if(f==6)x.D6=d;
                    if(f==7)x.D7=d;
                }
            }
            x.ex[12]=0;
            if(x.D3)x.weight=safe(W(x.weight)*fac[x.D3-1]);
            if(x.D7 && x.D5)x.weight=safe(W(x.weight)*fac[x.D5-1]);
            L.push_back(x);++delta_count;
        }
        return L;
    }

    struct Atom{
        Key key;
        Poly value;
    };
    unordered_map<Key,vector<Atom>,Hash> projected;
    size_t cells=0;
    const vector<Atom>& reduce(int level,const Powers&a,int q,int r,const Shift&sh){
        if(cells>(NMAX==5?90000:550000)){cells=0;projected.clear();}
        Key id{};
        for(int j=0;j<10;j++)id[j]=a[j];
        id[10]=q;id[11]=r;id[12]=level;
        for(int j=0;j<3;j++)id[13+j]=sh[j];
        auto ptr=projected.try_emplace(id);auto &dest=ptr.first->second;
        if(!ptr.second)return dest;
        int nactive=0,sel[10];
        for(int j=0;j<10;j++)if(a[j])sel[nactive++]=j;
        Table cache;
#ifdef V20RPAIR_SUPPORT
        auto S=subselect(level,a,q,r,sh);
        if(!S)return dest;
        for(int pi:*S){
            const auto&p=tab[level][pi];
#else
        for(auto&p:tab[level]){
#endif
            Z c=1;
            Powers top=p.u;
            for(int h=0;h<nactive;h++){
                int j=sel[h];
                if(p.u[j]<a[j]){c=0;break;}
                top[j]-=a[j];c=safe(W(c)*(fac[p.u[j]]/fac[top[j]]));
            }
            if(!c)continue;
            top[1]+=q;top[2]+=r;
            for(auto&v:powers(top,sh)){
                Key k=v.ex;
                k[0]=v.t1+p.t;k[1]=v.t2;k[2]=p.i;k[3]=p.l;k[4]=p.j;
                k[5]=v.D3;k[6]=v.D5;k[7]=v.D6;k[8]=v.D7;k[9]=v.outer;
                auto&u=cache[k];
                auto t=safe(W(c)*v.weight);
                for(int h=0;h<M;h++)if(p.val[h])u[h]=safe(W(u[h])+W(t)*p.val[h]);
            }
        }
        for(auto&x:cache)if(x.second!=Poly{})dest.push_back({x.first,x.second});
        cells+=dest.size();return dest;
    }
};

struct Reduced{
    Powers m;
    Shift sh;
    Poly val;
    Family&F;Table&out;
    Powers diff{},f{};
    int dv=0;
    void run(int w){
        for(int j=0;j<M;j++)if(val[j])dv=j;
#ifdef V20RPAIR_DET
        recurse(w,0,1);
#else
        recurse(w,1,1);
#endif
    }
    void recurse(int w,int j,Z c){
        for(;j<10;j++)if(m[j]){
            for(int a=0;a<=m[j];a++){
                diff[j]=a;
                recurse(w,j+1,c*choose(m[j],a)*(a%2?-1:1));
            }
            return;
        }
        for(int i=0;i<10;i++)f[i]=m[i]-diff[i];
        int i=f[0],b=f[1],d=f[2];
        for(int q=0;q<=b;q++)for(int r=0;r<=d;r++)for(int z=0;z<=min(q,r);z++){
            Z u=c*choose(b,q)*choose(d,r)*choose(q,z)*choose(r,z)*fac[z]*(z%2?-1:1);
            for(auto &x:F.reduce(w,diff,r-z,q-z,sh)){
                Key K=x.key;
                int I=K[2],L=n-3-K[4],A=3+K[3],H=1+I,a=A+L;
                int D3=K[5],D5=K[6],D6=K[7],D7=K[8],outer=K[9];
                int g0=a+b-q+f[3]+f[6],g1=a+d-r+f[4]+f[7];
                int a2=a+I-2-f[0]+D3;
#ifdef V20RPAIR_DET
                a2-=K[3];
#endif
                int g2=a2+f[5]+f[8],gH=H+f[9],k0=L-i-q-r+z+D3;
                K[0]+=1+m[3]+m[4]+m[5]-I;
                K[1]+=1+m[6]+m[7]+m[8]-I;
                K[2]=A;K[3]=a;K[4]=a2;K[5]=H;
                int rc=g0+g1+g2+gH-outer;
                if(D7){
                    int R=D7+k0;K[10]=1;K[8]=K[9]=0;
                    K[7]=R;rc-=k0+R+D5;K[14]+=g2-a2;
                    K[26]=a2-1;K[27]=-k0-1;K[28]=-R;K[29]=-D5;
                }else{
                    K[7]=-k0;K[8]=D5+k0;K[9]=D6+k0;
                    g0-=K[8];g1-=K[9];
                    rc-=K[8]+K[9];
                    K[14]+=g2-1;
                }
                K[6]=rc;K[11]+=g0-1;K[18]+=gH-1;K[25]=-rc;
                auto &P=out[K];
                for(int h=0;h<=dv;h++)if(val[h]){
                    Z c0=safe(W(u)*val[h]);
                    for(int j=0;j<M;j++)if(x.value[j]){
                        if(h+j>=M)throw invalid_argument("b degree");
                        P[h+j]=safe(W(P[h+j])+W(c0)*x.value[j]);
                    }
                }
            }
        }
    }
};

struct Line{
    Powers m;
    Shift sh;
    Poly v;
    int degree;
    Family &F;Table &out;
    int A=0,L=0,H=0,a2b=0,s0=0,s1=0;
    Poly w{};Powers top{},tail{};
    void consume(Z mult){
        auto *f=tail.data();
        int i=f[0],j=f[1],k=f[2];
        for(int q=0;q<=j;q++)for(int r=0;r<=k;r++)for(int z=0;z<=min(q,r);z++){
            Z u=mult*choose(j,q)*choose(k,r)*choose(q,z)*choose(r,z)*fac[z]*(z%2?-1:1);
            top[1]+=r-z;top[2]+=q-z;
            const auto &vals=F.powers(top,sh);
            top[1]-=r-z;top[2]-=q-z;
            for(auto &v:vals){
                int a=A+L;
                int g0=a+j-q+f[3]+f[6],g1=a+k-r+f[4]+f[7];
                int a2=a+a2b-f[0]+v.D3;
                int g2=a2+f[5]+f[8],gH=H+f[9],k0=L-i-q-r+z+v.D3;
                Key K=v.ex;
                K[0]=s0+v.t1;K[1]=s1+v.t2;K[2]=A;K[3]=a;K[4]=a2;K[5]=H;
                int rc=g0+g1+g2+gH-v.outer;
                if(v.D7){
                    int R=v.D7+k0; K[10]=1;
                    K[7]=R;rc-=k0+R+v.D5;
                    K[14]+=g2-a2;
                    K[26]=a2-1;K[27]=-k0-1;K[28]=-R;K[29]=-v.D5;
                }else{
                    K[7]=-k0;K[8]=v.D5+k0;K[9]=v.D6+k0;
                    g0-=K[8];g1-=K[9];
                    rc-=K[8]+K[9];
                    K[14]+=g2-1;
                }
                K[6]=rc;K[11]+=g0-1;K[18]+=gH-1;K[25]=-rc;
                auto &P=out[K];
                Z c=safe(W(u)*v.weight);
                for(int i=0;i<=degree;i++)P[i]=safe(W(P[i])+W(w[i])*c);
            }
        }
    }
    void diff(const Powers&g,int j,Z fact){
        for(;j<10;j++){
            int m0=m[j],u0=g[j];int r=min(m0,u0);
            if(!r){top[j]=u0;tail[j]=m0;continue;}
            for(int a=0;a<=r;a++){
                top[j]=u0-a;tail[j]=m0-a;
                diff(g,j+1,fact*(a%2?-1:1)*choose(m0,a)*choose(u0,a)*fac[a]);
            }
            return;
        }
        consume(fact);
    }
    void run(int w0){
        int dv=M-1;
        while(dv>0 && !v[dv])dv--;
        for(auto &p:tab[w0]){
            int dq=M-1;
            while(dq>0 && !p.val[dq])dq--;
            degree=dq+dv;
            if(degree>=M)throw overflow_error("polynomial degree");
            for(int k=0;k<=degree;k++){
                W r=0;
                for(int j=max(0,k-dq);j<=min(k,dv);j++)r+=W(p.val[k-j])*v[j];
                w[k]=safe(r);
            }
            A=3+p.l;L=n-3-p.j;H=1+p.i+(direct?p.l:0);
            int m=H-1;
            s0=1+this->m[3]+this->m[4]+this->m[5]+p.t-m;
            s1=1+this->m[6]+this->m[7]+this->m[8]-m;
            a2b=p.i-2;
#ifdef V20RPAIR_DET
            a2b-=p.l;
#endif
            diff(p.u,0,1);
            if(NMAX==5 && out.size()>140000)emit_chunk();
        }
    }
};

/*
 Quotient by overall dual energy.  On a chain of vanishing subsets each
 nonpositive affine exponent costs at most one b pole.  A subset with a
 disconnected incidence graph factors into its connected components.
*/
int pole_bound(const Key& K) {
    const int n=K[10]?5:4, all=(1<<n)-1;
    int v[32]={},f[32]={},hom=-n;
    for(int j=1;j<(K[10]?20:16);j++){
        int e=K[10+j];
        hom-=e;
        if(!e)continue;
        int m=j;
        if(n==5) m=j<16?((j&3)|((j&4)?12:0)|((j&8)?16:0)):(j==16?4:j==17?8:j==18?11:9);
        v[m]+=e;
    }
    v[2]+=hom;
    for(int i=1;i<=all;i<<=1)for(int m=0;m<=all;m+=2*i)
        for(int j=m;j<m+i;j++)v[j+i]+=v[j];
    for(int m=1;m<all;m++){
        int h=0;
        for(int w=m;w;w&=w-1)h=max(h,f[m^(w&-w)]);
        f[m]=h+(v[m]+__builtin_popcount(m)<=0);
    }
    int h=0;
    for(int w=1;w<=all;w<<=1)h=max(h,f[all^w]);
    return h;
}
int gamma_val(const Key& K) {
    int r=-(K[0]<=0)-(K[1]<=0)+(K[0]+K[1]<=0)-(K[6]<=0)
          +(K[2]<=0)+(K[3]<=0)+(K[4]<=0)+(K[5]<=0)-(K[7]<=0);
    if(!K[10])r-=(K[8]<=0)+(K[9]<=0);
    return r;
}

int connected_bound(const Key& K){
    int n=K[10]?5:4,all=(1<<n)-1,hom=-n;
    int v[32]={},f[32]={};unsigned has=0;
    for(int j=1;j<(K[10]?20:16);j++){
        int e=K[10+j];hom-=e;
        int m=j;
        if(n==5)m=j<16?((j&3)|((j&4)?12:0)|((j&8)?16:0)):(j==16?4:j==17?8:j==18?11:9);
        v[m]+=e;
        if((e<0||j==18) && (m&(m-1)))has|=1u<<m;
    }
    v[2]+=hom;
    for(int i=1;i<=all;i<<=1)for(int m=0;m<=all;m+=2*i)
        for(int j=m;j<m+i;j++)v[j+i]+=v[j];
    for(int m=1;m<all;m++){
        if(!(m&(m-1))){f[m]=(v[m]+1<=0);continue;}
        int h0=m&-m;
        for(;;){
            int a0=h0;
            for(unsigned k=has;k;k&=k-1){
                int e=__builtin_ctz(k);
                if((e&m)==e && (e&h0))h0|=e;
            }
            if(a0==h0)break;
        }
        if(h0!=m){f[m]=f[h0]+f[m^h0];continue;}
        int h=0;
        for(int w=m;w;w&=w-1)h=max(h,f[m^(w&-w)]);
        f[m]=h+(v[m]+__builtin_popcount(m)<=0);
    }
    int h=0;
    for(int w=1;w<=all;w<<=1)h=max(h,f[all^w]);
    return h;
}

// Sparse exact jets for b^0..b^4 in the b^6-normalised m=2 Wilson coefficient.
#include <gmp.h>
#include <map>
#include <string>
#include <cassert>
#include <numeric>
#include <ctime>
#include <functional>
#include <cstdlib>
using namespace std;
// d[j]=d[0]*mult^j. The choice of scale is checked at *every* division.
struct Integer {
    mpz_t a;
    Integer(){mpz_init(a);}
    Integer(const Integer &v){mpz_init_set(a,v.a);}
    Integer(Integer&&v){mpz_init(a);mpz_swap(a,v.a);}
    Integer&operator=(const Integer&v){if(&v!=this)mpz_set(a,v.a);return *this;}
    Integer&operator=(Integer&&v){mpz_swap(a,v.a);return *this;}
    ~Integer(){mpz_clear(a);}
    bool nonzero()const{return mpz_sgn(a)!=0;}
    void add(const Integer&v,long x){
        if(x==1)mpz_add(a,a,v.a);else if(x==-1)mpz_sub(a,a,v.a);
        else if(x>0)mpz_addmul_ui(a,v.a,x);
        else if(x<0)mpz_submul_ui(a,v.a,-x);
    }
    void div(long x){
        if(!mpz_divisible_ui_p(a,x>0?x:-x))throw invalid_argument("increase integer scale for "+to_string(x));
        mpz_divexact_ui(a,a,x>0?x:-x);
        if(x<0)mpz_neg(a,a);
    }
    void mul(long x){mpz_mul_si(a,a,x);}
    void print(ostream&out)const{char s[500];assert(mpz_sizeinbase(a,10)<490);mpz_get_str(s,10,a);out<<s;}
};
constexpr long mult=232792560; // 1..22
Integer start_scale;
struct Jet{
    Integer a[5];
    bool empty()const{for(auto&x:a)if(x.nonzero())return false;return true;}
    int val()const{for(int i=0;i<=4;i++)if(a[i].nonzero())return i;return 5;}
    void add(const Jet &x,long c=1){
        if(!c)return;
        for(int i=0;i<=4;i++)if(x.a[i].nonzero())a[i].add(x.a[i],c);
    }
    void times(long c){for(auto&w:a)if(w.nonzero())w.mul(c);}
    void factor(int c,int d,bool inv=false){
        // denominator or numerator with b peeled off if c=0.
        if(!c)c=d,d=0;
        if(inv){
            for(int j=0;j<=4;j++){
                if(j && d && a[j-1].nonzero()){
                    Integer t=a[j-1];t.mul(mult);a[j].add(t,-d);
                }
                if(c!=1&&a[j].nonzero())a[j].div(c);
            }
        }else for(int j=4;j>=0;j--){
            if(c!=1&&a[j].nonzero())a[j].mul(c);
            if(j&&d&&a[j-1].nonzero()){
                Integer t=a[j-1];t.mul(mult);a[j].add(t,d);
            }
        }
    }
    void poch(int x,int d,bool inv=false){
        for(int m=1;m<x;m++)factor(m,d,inv);
        for(int m=x;m<1;m++)factor(m,d,!inv);
    }
    void add_poly(const Jet &g,const Poly &p,int cap){
        Integer fac;
        for(int i=0;i<=cap;i++)if(p[i]){
            UZ h=p[i]<0?-UZ(p[i]):UZ(p[i]);
            mpz_import(fac.a,1,1,sizeof(h),0,0,&h);
            if(p[i]<0)mpz_neg(fac.a,fac.a);
            for(int j=0;j<i;j++)fac.mul(mult);
            for(int j=0;j<=4-i;j++)if(g.a[j].nonzero())mpz_addmul(a[i+j].a,g.a[j].a,fac.a);
        }
    }
};
int gamma_val(const Key&);
Jet gamma_jet(const Key&K){
    Jet x;
    int v=3-K[10]+gamma_val(K);
    assert(v>=0);
    if(v>4)return x;
    x.a[v]=start_scale;
    for(int i=1;i<=v;i++)x.a[v].mul(mult);
    x.poch(K[0],1);x.poch(K[1],1);x.poch(K[6],7);
    x.poch(K[7],K[10]?1:-1);
    if(!K[10]){x.poch(K[8],1);x.poch(K[9],1);}
    x.poch(K[0]+K[1],2,true);
    x.poch(K[2],2,true);x.poch(K[3],3,true);
    x.poch(K[4],2,true);x.poch(K[5],1,true);
    return x;
}
struct Step{
    int slot,sg; // power shift and sign of r_j-r_i
};
struct Move{int residue,row,c;};
struct Axis{
    int dim=0,m=0;
    vector<int> slots;
    vector<vector<Step>> diff;
    // op[active root, current exponent, input row] -> residue, row and matrix element
    vector<vector<vector<Move>>> op;
    vector<vector<vector<Move>>> Y;
    void setup(istream &in){
        in>>dim>>m; slots.resize(m);diff.assign(m,vector<Step>(m));
        for(auto &v:slots)in>>v;
        for(auto &d:diff)for(auto&t:d)in>>t.slot>>t.sg;
        op.assign(m+1,vector<vector<Move>>(dim));Y.assign(m,vector<vector<Move>>(dim));
        for(int stage=0;stage<2;stage++){
            int n;in>>n;
            while(n--){
                int i,r,j,k,c;in>>i>>r>>j>>k>>c;
                (stage?Y:op)[i][r].push_back({j,k,c});
            }
        }
        assert(in);
    }
};
struct Sparse{
    using H=unordered_map<Key,Jet,Hash>;
    map<int,H> buckets;
    size_t total=0;
    Axis E;
    Sparse *next=nullptr;
    int rank(const Key&K){if(!next)return 0;
        int pos=0,neg=0;
        for(int i:E.slots)if(K[i]>0)pos+=K[i];else neg-=K[i];
        return (pos<<16)+((pos-max(0,int(K[E.slots[0]])))<<8)+(neg?neg:128);
    }
    Jet &get(const Key&K){
        auto&u=buckets[rank(K)];
        auto r=u.try_emplace(K);
        total+=r.second;
        return r.first->second;
    }
    void reduce(const Key&K,Jet&v,int rank0){
        int i=-1,j=-1,p=-1;
        for(int l=0;l<E.m;l++){
            int h=K[E.slots[l]];
            if(h>0)p=l;
            if(h<0){if(i<0)i=l;else if(j<0)j=l;}
        }
        auto idx=K[0];
        auto T=K;
        auto at=[&](int a,int b){
            auto S=E.diff[a][b];if(S.slot<0)throw invalid_argument("unexpected affine difference");
            return S;
        };
        auto mv=[&](int h,int d){if(h)T[h]+=d;};
        auto step=[&](Jet&z,int c,int axis,int shift){
            mv(axis,shift);
            assert(rank(T)<rank0);
            get(T).add(z,c);mv(axis,-shift);
        };
        if(p>=0 && (p||i>=0)){
            int q=max(0,i);auto x=at(p,q);
            T[E.slots[p]]--;
            step(v,x.sg,x.slot,1);
            step(v,1,E.slots[q],1);
        }else if(j>=0){
            auto d=at(i,j);
            mv(d.slot,-1);
            step(v,d.sg,E.slots[i],1);
            step(v,-d.sg,E.slots[j],1);
        }else if(i>=0 && K[E.slots[i]]==-1){
            T[E.slots[i]]=0;
            for(auto &r:E.Y[i][idx]){
                T[0]=r.row;
                next->get(T).add(v,r.c);
            }
        }else{
            // One pure pole (or a polynomial) costs at least one b.
            int val=v.val();if(val>=4)return;
            int divisor=-1-K[E.slots[max(0,i)]];
            Jet z[4];
            for(int a=0;a<4-val;a++){
                // z_a=(b/divisor)^(a+1)*v
                auto &prev=a?z[a-1]:v;
                for(int b=val+a+1;b<=4;b++)if(prev.a[b-1].nonzero()){
                    z[a].a[b]=prev.a[b-1];
                    if(mult%divisor==0)z[a].a[b].mul(mult/divisor);
                    else{z[a].a[b].mul(mult);z[a].a[b].div(divisor);}
                }
            }
            if(i>=0)T[E.slots[i]]++;
            for(auto &r:E.op[i>=0?i:E.m][idx]){
                int a=r.residue/E.m,j=r.residue%E.m;
                if(a>=4-val)continue;
                T[0]=r.row;
                auto d=at(max(0,i),j);
                if(i<0){
                    mv(d.slot,1);
                    step(z[a],r.c*d.sg,E.slots[j],-1);
                    mv(d.slot,-1);
                }else{
                    mv(d.slot,-1);
                    step(z[a],-r.c*d.sg,0,0);
                    T[E.slots[i]]++;
                    step(z[a],r.c*d.sg,E.slots[j],-1);
                    T[E.slots[i]]--;
                    mv(d.slot,1);
                }
            }
        }
    }
    long long steps=0;
    void run(){
        if(!next)return;
        while(!buckets.empty()){
            auto it=prev(buckets.end());
            auto&L=it->second;
            for(auto &v:L){
                if(!v.second.empty()){
                    steps++;
                    reduce(v.first,v.second,it->first);
                }
                if(next->next && next->total>80000)next->run();
            }
            total-=L.size();buckets.erase(it);
        }
    }
};

// Projective IBP in the original positive dual energy cone. No resultants are
// generated. Slopes live only on singleton, total and 01d sums.
struct Projective{
    using H=unordered_map<Key,Jet,Hash>;
    struct Info{
        vector<int> neg;
        vector<array<int,20>> free;
        vector<array<int,20>> column;
        bool circuit=false;
    };
    unordered_map<uint32_t,Info> cached;
    map<int,H> buckets;
    int n=0,N=0;
    int mask[20]={},beta[20]={};
    size_t total=0,steps=0;
    Sparse *target=nullptr;
    void setup(int sev,Sparse *s){
        target=s;n=4+sev;N=16+4*sev;
        for(int j=1;j<N;j++)
            mask[j]=sev?(j<16?((j&3)|((j&4)?12:0)|((j&8)?16:0)):(j==16?4:j==17?8:j==18?11:9)):j;
        beta[1]=beta[2]=2+sev;beta[8]=1;beta[15]=-7;
        if(sev)beta[16]=2,beta[17]=-1,beta[18]=-1;
        else beta[4]=2;
    }
    static void reduce_vec(array<int,20>&v){
        int g=0;for(int a:v)g=std::gcd(g,a);
        if(g>1)for(int &a:v)a/=g;
    }
    Info &basis(uint32_t sig){
        auto p=cached.try_emplace(sig);
        auto &G=p.first->second;
        if(!p.second)return G;
        vector<array<int,20>> U(n);
        for(int i=0;i<n;i++)for(int k=1;k<N;k++)U[i][k]=(mask[k]>>i)&1;
        for(int k=1;k<N;k++)if(sig>>k&1){
            auto u=find_if(U.begin(),U.end(),[k](const auto&v){return v[k]!=0;});
            if(u==U.end()){
                // L_k=sum_j (x_j . L_k)/(x_j . L_j) L_j.
                array<int,20> rel{};rel[k]=1;
                for(int t=0;t<int(G.neg.size());t++){
                    int j=G.neg[t];auto&w=G.column[t];
                    for(int&a:rel)a*=w[j];
                    rel[j]=(rel[k]/w[j])*w[k];
                    reduce_vec(rel);
                }
                G.circuit=true;G.column.assign(1,rel);G.neg={k};
                return G;
            }
            auto v=*u;U.erase(u);
            auto eliminate=[&](auto&z){
                if(!z[k])return;
                int q=z[k];
                for(int j=0;j<N;j++)z[j]=z[j]*v[k]-v[j]*q;
                reduce_vec(z);
            };
            for(auto&z:U)eliminate(z);
            for(auto&z:G.column)eliminate(z);
            G.neg.push_back(k);G.column.push_back(v);
        }
        G.free=move(U);
        return G;
    }
    int rank(const Key&x,int v)const{
        int h=0,p=0;
        for(int i=1;i<N;i++){
            h+=i*x[i];if(x[i]>0)p+=x[i];
        }
        assert(abs(h)<2048);
        return ((p*5+(4-v))<<12)+2048+h;
    }
#ifdef V20RPAIR_PACK
    // Merge all coefficient degrees at a positive-degree descent. For
    // fixed positive degree a rise in sum i*k_i requires activating an
    // absent twisted divisor, hence an extra b. The resulting secondary
    // level never exceeds the actual valuation.
    vector<H*> levels;
    int last=-1;
    void offer(const Key&x,const Jet&v,int c=1,int cap=INT32_MAX){
        if(!c||v.empty())return;
        int start=rank(x,0),p=start;
        if(cap!=INT32_MAX&&(start>>12)/5==(cap>>12)/5){
            int charge=4-(cap>>12)%5;
            if((start&4095)>=(cap&4095))++charge;
            assert(charge<=v.val());
            p-=charge<<12;
        }
        assert(p<cap && p>=0);
        if(p>=int(levels.size()))levels.resize((p+65536)&~65535,nullptr);
        last=max(last,p);
        if(!levels[p])levels[p]=new H;
        auto r=levels[p]->try_emplace(x);total+=r.second;
        r.first->second.add(v,c);
    }
#else
    void offer(const Key&x,const Jet&v,int c=1,int cap=INT32_MAX){
        int val=v.val();if(val>4||!c)return;
        int p=rank(x,val);assert(p<cap);
        auto r=buckets[p].try_emplace(x);total+=r.second;
        r.first->second.add(v,c);
    }
#endif
    void step(const Key&x,Jet&v,int cap){
        if(v.empty())return;
        ++steps;
        uint32_t sig=0;
        for(int i=1;i<N;i++)if(x[i]<0)sig|=1u<<i;
        int need=v.val()+n-5;
#ifdef V20RPAIR_HOLD
        // A simple basis needs n independent negative forms. Every new
        // negative form costs a b even if the old ones contained a circuit.
        if(need>=__builtin_popcount(sig))return;
#endif
        if(need>0){
            Key T{};T[10]=n-4;copy(x.begin()+1,x.begin()+N,T.begin()+11);T[12]=0;
            int h=connected_bound(T);if(h<need)return;
            if(h<n-1)for(int i=h+6-n;i<5;i++)mpz_set_ui(v.a[i].a,0);
        }
        Info &G=basis(sig);
        auto u=x;
        auto div=[&](int y){if(y!=1)for(auto &a:v.a)if(a.nonzero())a.div(y);};
        if(G.circuit){
            auto&r=G.column[0];int p=G.neg[0];
            div(r[p]);u[p]--;
            for(int j=1;j<p;j++)if(r[j]){
                u[j]++;offer(u,v,r[j],cap);u[j]--;
            }
            return;
        }
#ifdef V20RPAIR_PACK
        if(v.val()+n-int(G.neg.size())>4)return;
#endif
        int best=INT32_MAX,ii=-1;
        for(int t=0;t<int(G.neg.size());t++){
            int i=G.neg[t];
            if(x[i]>=-1)continue;
            auto&w=G.column[t];
            int score=0;
            for(int j=1;j<N;j++)if(j!=i&&w[j]){
                score+=(x[j]>0?10:(beta[j]!=0));
            }
            if(score<best)best=score,ii=t;
        }
        if(ii==-1){
            assert(int(G.neg.size())==n);
            u[2]=0;
            target->get(u).add(v,(n==5&&u[16]%2)?-1:1);
            return;
        }
        {
            int p=-1,cnt=INT32_MAX;
            for(int j=1;j<N;j++)if(x[j]>0){
                if(any_of(G.free.begin(),G.free.end(),[j](auto&f){return f[j]!=0;}))continue;
                int g=0;for(auto&z:G.column)g+=z[j]!=0;
                if(g<cnt)cnt=g,p=j;
            }
            if(p!=-1){
            u[p]--;
            for(int t=0;t<int(G.neg.size());t++){
                int i=G.neg[t];auto&w=G.column[t];
                if(!w[p])continue;
                u[i]++;
                if(w[p]%w[i]==0)offer(u,v,w[p]/w[i],cap);
                else {
                    Jet z=v;for(auto&a:z.a)if(a.nonzero())a.div(w[i]);
                    offer(u,z,w[p],cap);
                }
                u[i]--;
            }
            return;
            }
        }
        // Free tangent directions annihilating the other denominators can
        // also be used to kill as many numerator factors as possible.
        auto w=G.column[ii];int i=G.neg[ii];
        if(best>=10 && !G.free.empty()){
            for(int t=0;t<int(G.neg.size());t++){
                int r=G.neg[t];if(x[r]>-2)continue;
                auto q=G.column[t];auto U=G.free;
                for(int j=1;j<N;j++)if(x[j]>0 && q[j]){
                    auto it=find_if(U.begin(),U.end(),[j](auto&z){return z[j]!=0;});
                    if(it==U.end())continue;
                    auto v=*it;U.erase(it);
                    auto elim=[&](auto&z){
                        if(!z[j])return;
                        int m=z[j];for(int k=1;k<N;k++)z[k]=z[k]*v[j]-v[k]*m;
                        reduce_vec(z);
                    };
                    for(auto&z:U)elim(z);
                    elim(q);
                }
                int score=0;
                for(int j=1;j<N;j++)if(j!=r && q[j])score+=(x[j]>0?10:(beta[j]!=0));
                if(score<best)best=score,i=r,w=q;
            }
        }
        div(w[i]);
        v.factor(-x[i]-1,-beta[i],true);
        u[i]++;
        Jet a;
        for(int k=1;k<=4;k++)if(v.a[k-1].nonzero()){
            a.a[k]=v.a[k-1];a.a[k].mul(mult);
        }
        for(int j=1;j<N;j++)if(j!=i&&w[j]&&(x[j]||beta[j])){
            assert(x[j]>=0);u[j]--;
            if(x[j])offer(u,v,x[j]*w[j],cap);
            if(beta[j])offer(u,a,beta[j]*w[j],cap);
            u[j]++;
        }
    }
    void run(bool complete){
        if(!total)return;
#ifdef V20RPAIR_HOLD
        // Keep the shared low-degree states until they can be summed
        // across large source chunks. A bounded draining rule prevents
        // the retained states from growing with the order of the input.
        int floor=(complete||total>=175000)?0:((n-1)*5<<12);
        if(last<floor)return;
#else
        int floor=0;
        (void)complete;
#endif
        cerr<<"d="<<n<<" projected in "<<total<<" at "<<double(clock())/CLOCKS_PER_SEC<<endl;
#ifdef V20RPAIR_PACK
        while(last>=floor){
            H*t=levels[last];
            if(t){
                for(auto&g:*t)step(g.first,g.second,last);
                total-=t->size();delete t;levels[last]=nullptr;
            }
            --last;
        }
#else
        while(!buckets.empty()){
            auto p=prev(buckets.end());
            for(auto&g:p->second)step(g.first,g.second,p->first);
            total-=p->second.size();
            buckets.erase(p);
        }
#endif
        cerr<<"d="<<n<<" projected to "<<target->total<<" logarithmic forms after "<<steps
            <<" total steps at "<<double(clock())/CLOCKS_PER_SEC<<endl;
    }
};

struct Engine{
    Projective proj[2];
    Sparse axis[2][4];
    unordered_map<Key,Jet,Hash> memo;
    Engine(const char*fname){
        ifstream in(fname);
        for(int s=0;s<=1;s++){
            for(int j=0;j<2+s;j++){
                axis[s][j].next=&axis[s][j+1];
                axis[s][j].E.setup(in);
            }
        }
        for(int s=0;s<=1;s++)proj[s].setup(s,&axis[s][0]);
        mpz_fac_ui(start_scale.a,30);
        mpz_pow_ui(start_scale.a,start_scale.a,4);
    }
    void add(const Key &x,const Poly &p,int cap){
        int sev=x[10];
        Key k=x,T{};
        memset(k.data()+11,0,19);
        if(memo.size()>70000)memo.clear();
        auto memo0=memo.try_emplace(k);
        if(memo0.second)memo0.first->second=gamma_jet(k);
        auto&g=memo0.first->second;
        if(g.empty())return;
        copy(x.begin()+11,x.end(),T.begin()+1);
        int hom=-4-sev;
        for(int j=1;j<16+4*sev;j++)hom-=T[j];
        T[2]=hom;
        Jet z;z.add_poly(g,p,min(4,cap));
        proj[sev].offer(T,z);
    }
    void sweep(bool all){
        for(int sev=0;sev<=1;sev++){
            if(all||proj[sev].total>(NMAX==5?32000:85000))proj[sev].run(all);
            if(!all)continue;
            for(int k=0;k<=1+sev;k++){
                auto&S=axis[sev][k];
                if(!all&&S.total<48000)continue;
                cerr<<sev<<":"<<k<<" reducing "<<S.total<<" at "<<double(clock())/CLOCKS_PER_SEC<<endl;
                S.run();
                cerr<<" -> "<<S.next->total<<" after "<<S.steps<<" steps at "<<double(clock())/CLOCKS_PER_SEC<<endl;
            }
        }
    }
    void write(ostream&out){
        sweep(true);
        start_scale.print(out);out<<" "<<mult<<endl;
        for(int sev=0;sev<=1;sev++){
            auto &M=axis[sev][2+sev];
            for(auto &g:M.buckets[0]){
                auto &K=g.first;
                if(g.second.empty())continue;
                for(int j=2;j<=19;j++)if(j!=3&&K[j])throw invalid_argument("unintegrated powers");
                out<<sev<<" "<<int(K[0])<<" "<<int(K[1])<<" "<<int(K[3])<<" "<<int(K[20]);
                for(auto &x:g.second.a){out<<" ";x.print(out);}
                out<<"\n";
            }
        }
    }
};

int main(int argc,char **argv){
    if(argc!=5)return 1;
    Engine engine(argv[4]);
    ifstream in(argv[1]);int c=atoi(argv[2]);
    fac[0]=1;for(int i=1;i<=20;i++)fac[i]=fac[i-1]*i;
    int N=0;in>>n>>N;
    bool verify=getenv("V20RPAIR_CHECK")!=nullptr;
    int sample2=0,sample3=0;
    if(n<0){direct=true;n=-n;}
    if(!in || n<1 || n>NMAX)throw invalid_argument("input");
    while(N--){
        int j;Corr x;in>>j>>x.i>>x.l>>x.j>>x.t;
        for(int &u:x.u)in>>u;
        for(auto &v:x.val)in>>v;
        tab[j].push_back(x);
    }
    Table out;
    int cnt=0;Family F;
    Masks prev{};
    int col0;
    ofstream fo(argv[3]);size_t count=0,total=0;
#ifdef V20RPAIR_PACK
    unordered_map<Key,int,Hash> heights;
#endif
    auto flush_chunk=[&](){
        for(auto &v:out){
            if(v.second==Poly{})continue;
            total++;
#ifdef V20RPAIR_PACK
            int g=gamma_val(v.first),j=0;
            while(j<M&&!v.second[j])++j;
            if(g+j>1+v.first[10])continue;
            Key idx=v.first;memset(idx.data(),0,10);
            auto hit=heights.try_emplace(idx);
            if(hit.second)hit.first->second=connected_bound(idx);
            int cap=hit.first->second-2-g;
#else
            int h=connected_bound(v.first),cap=h-2-gamma_val(v.first);
#endif
            if(cap<0)continue;
            for(int j=cap+1;j<M;j++)v.second[j]=0;
            if(v.second==Poly{})continue;
            engine.add(v.first,v.second,cap);count++;
        }
        out.clear();
#ifdef V20RPAIR_PACK
        heights.clear();
#endif
        engine.sweep(false);
    };
    emit_chunk=flush_chunk;
    while(in>>col0){
        Masks E;Powers m;Shift sh;int w;
        for(auto &u:E)in>>u;
        for(auto &u:m)in>>u;
        for(auto &u:sh)in>>u;
        in>>w;
        Poly val;
        for(auto &x:val)in>>x;
        if(!in)throw runtime_error("bad input");
        if(col0!=c)continue;
        if(prev!=E){F.setup(E);prev=E;}
        if(w>=2&&!direct && !(NMAX==5 && c==6 && w>=3)){
            Reduced row{m,sh,val,F,out};row.run(w);
            if(verify && ((w==3&&sample3<3)||(w==2&&sample2<12))){
                Table cur,ref;
                Reduced check{m,sh,val,F,cur};check.run(w);
                Line raw{m,sh,val,0,F,ref};raw.run(w);
                for(auto&x:ref)if(cur[x.first]!=x.second)throw logic_error("projected source mismatch");
                for(auto&x:cur)if(ref[x.first]!=x.second)throw logic_error("projected source extra");
                if(w==3)sample3++;else sample2++;
            }
        }else {Line row{m,sh,val,0,F,out};row.run(w);}
        if(++cnt%15000==0)cerr<<c<<" records "<<cnt<<" unique "<<out.size()<<endl;
        if(out.size()>(NMAX==5?140000:450000))flush_chunk();
    }
    flush_chunk();
    cerr<<c<<" n="<<n<<" records "<<cnt<<" candidates "<<total<<" written "<<count<<endl;
    if(verify)cerr<<"compared "<<sample2<<" order2 and "<<sample3<<" order3 direct rows"<<endl;
    engine.write(fo);return !fo;
}
