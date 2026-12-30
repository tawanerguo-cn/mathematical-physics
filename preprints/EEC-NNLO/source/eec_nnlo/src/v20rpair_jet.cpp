// Checked integer accumulator for the Schur expansion through n=4.
// The complete rational Python reference has no order bound.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <iostream>
#include <unordered_map>
#include <vector>
#include <stdexcept>
using namespace std;
using Z=int64_t;
using W=__int128;
Z safe(W v){
    if(v>INT64_MAX || v<INT64_MIN)throw overflow_error("integer coefficient");
    return Z(v);
}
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
struct Family{
    vector<int> E;
    Masks init{};
    vector<int> idi[13];
    unordered_map<uint64_t,vector<Delta>> lookup;
    void setup(const Masks &e){
        E.clear();init={};lookup.clear();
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
    }
    const vector<Delta>& powers(Powers z,const Shift &sh){
        uint64_t k=0;
        for(int w:z)k=(k<<4)|w;
        for(int w:sh)k=(k<<4)|w;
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
            L.push_back(x);
        }
        return L;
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
            diff(p.u,0,1);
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
            uint64_t h=p[i]<0?-(uint64_t)p[i]:p[i];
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
struct Engine{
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
        mpz_fac_ui(start_scale.a,15);
        mpz_pow_ui(start_scale.a,start_scale.a,4);
    }
    void add(const Key &x,const Poly &p,int cap){
        int sev=x[10];
        Key k=x,T{};
        memset(k.data()+11,0,19);
        auto memo0=memo.try_emplace(k);
        if(memo0.second)memo0.first->second=gamma_jet(k);
        auto&g=memo0.first->second;
        if(g.empty())return;
        copy(x.begin()+11,x.end(),T.begin()+1);
        int sg=sev&&(T[16]%2)?-1:1;
        if(sg==1)axis[sev][0].get(T).add_poly(g,p,min(cap,4));
        else{
            Poly P=p;for(auto &v:P)v=-v;
            axis[sev][0].get(T).add_poly(g,P,min(cap,4));
        }
    }
    void sweep(bool all){
        for(int sev=0;sev<=1;sev++){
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
    if(n<0){direct=true;n=-n;}
    if(!in || n<1 || n>4)throw invalid_argument("input");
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
    auto flush_chunk=[&](){
        for(auto &v:out){
            if(v.second==Poly{})continue;
            total++;
            int h=connected_bound(v.first),cap=h-2-gamma_val(v.first);
            if(cap<0)continue;
            for(int j=cap+1;j<M;j++)v.second[j]=0;
            if(v.second==Poly{})continue;
            engine.add(v.first,v.second,cap);count++;
        }
        out.clear();engine.sweep(false);
    };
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
        Line row{m,sh,val,0,F,out};
        row.run(w);
        if(++cnt%15000==0)cerr<<c<<" records "<<cnt<<" unique "<<out.size()<<endl;
        if(out.size()>300000)flush_chunk();
    }
    flush_chunk();
    cerr<<c<<" n="<<n<<" records "<<cnt<<" candidates "<<total<<" written "<<count<<endl;
    engine.write(fo);return !fo;
}
