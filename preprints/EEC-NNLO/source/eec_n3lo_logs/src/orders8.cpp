// External angular/energy profiles. Input uses the parent-first masks of external.prep.
// Search homogeneous positive kernels only. No graph pairs enter this calculation.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <ctime>
#include <iostream>
#include <numeric>
#include <set>
#include <unordered_map>
#include <vector>
using namespace std;
#ifdef NDEBUG
#error "This verifier requires assertions"
#endif
using Z = long long;
using Bits = __uint128_t;
constexpr int N=8, D=2*N-3, R=77;
using Word=array<int,N>;
using Row=array<int,D>;
using Key=vector<uint16_t>;
using Answers=vector<Row>;
using Counts=array<Z,10>;
int n;
struct Order {
    array<uint8_t,N> value{};
    int m=0, violations=0;
};
vector<Order> orders;
void generate(int i,int used,Order a){
    if(i==n){
        if(used+1!=(1<<(a.m+1)))return;
        // Compare consecutive equally shaped sibling subtrees of len leaves.
        for(int len=1;2*len<n;len++)for(int j=1;j+2*len<=n;j++){
            for(int k=0;k<len;k++){
                int d=a.value[j+k]-a.value[j+len+k];
                if(!d)continue;
                if(d>0)a.violations|=1<<((len-1)*N+j);
                break;
            }
        }
        orders.push_back(a);
        return;
    }
    if(a.m+1-__builtin_popcount(used)>n-i)return;
    for(int j=0;j<=a.m;j++){
        a.value[i]=j;
        generate(i+1,used|(1<<j),a);
    }
}
inline int pop(Bits f){return __builtin_popcountll(uint64_t(f))+__builtin_popcountll(uint64_t(f>>64));}
inline int first(Bits f){
    assert(f);
    if(uint64_t(f))return __builtin_ctzll(uint64_t(f));
    return 64+__builtin_ctzll(uint64_t(f>>64));
}
int dim;
struct Basis {
    Row row[D];
    int pos[D]{};
};
Basis depth[D];
Row normals[R];
Bits compatible[R];
set<Row> roots;
Counts stats;
inline bool mixed(const Row& a){
    bool u=false,v=false;
    for(int j=0;j<dim;j++){u|=a[j]>0;v|=a[j]<0;}
    return u&&v;
}
// Both inputs are primitive rows. Bound intermediates before the next product.
void eliminate(Row& a,const Row& b,int p){
    int x=a[p],y=b[p];
    if(!x)return;
    int g=gcd(x,y);
    x/=g;y/=g;
    int common=0;
    for(int j=0;j<dim;j++){
        Z z=Z(y)*a[j]-Z(x)*b[j];
        assert(abs(z)<1000000000);
        a[j]=int(z);
        common=gcd(common,a[j]);
    }
    if(common>1)for(int j=0;j<dim;j++)a[j]/=common;
}
void search(Bits available,int r){
    stats[6]++;
    const Basis& a=depth[r];
    if(r==dim-1){
        int mask=(1<<dim)-1;
        for(int k=0;k<r;k++)mask^=1<<a.pos[k];
        int freevar=__builtin_ctz(mask);
        Row x{};
        Z den=1;
        for(int k=0;k<r;k++){
            int c=abs(a.row[k][a.pos[k]]);
            den=den/gcd(den,Z(c))*c;
            assert(den<10000000);
        }
        x[freevar]=int(den);
        for(int k=0;k<r;k++){
            int p=a.pos[k];
            Z val=-(den/a.row[k][p])*a.row[k][freevar];
            assert(0<val&&val<10000000);
            x[p]=int(val);
        }
        assert(accumulate(x.begin(),x.begin()+dim,0,[](int g,int z){return gcd(g,z);})==1);
        roots.insert(x);
        return;
    }
    auto& next=depth[r+1];
    int need=dim-1-r;
    while(pop(available)>=need){
        int i=first(available);
        available&=available-1;
        Bits rem=available&compatible[i];
        if(pop(rem)<need-1)continue;
        Row v=normals[i];
        for(int k=0;k<r;k++)if(v[a.pos[k]])eliminate(v,a.row[k],a.pos[k]);
        if(!mixed(v))continue;
        int p=0;
        while(!v[p])p++;
        bool ok=true;
        for(int k=0;k<r;k++){
            next.pos[k]=a.pos[k];
            auto& w=next.row[k];
            w=a.row[k];
            if(w[p]){
                eliminate(w,v,p);
                if(!mixed(w)){ok=false;break;}
            }
        }
        if(!ok)continue;
        next.row[r]=v;
        next.pos[r]=p;
        search(rem,r+1);
    }
}
struct Hash {
    size_t operator()(const Key& k)const{
        uint64_t x=0;
        for(auto v:k)x=(x*65599)^v;
        return size_t(x^(x>>29));
    }
};
unordered_map<Key,Answers,Hash> memo;
const Answers& solve(const Key& key,int m,int t){
    // A cache is local to a hierarchy. Each code gives the two supports.
    auto [it,create]=memo.try_emplace(key);
    if(!create)return it->second;
    stats[5]++;
    dim=m+t-1;
    assert(dim<=D&&dim>=2);
    int l=int(key.size())-1;
    assert(l>0&&l<=R);
    int emask=(1<<m)-1;
    Bits all=(Bits(1)<<l)-1;
    for(int i=0;i<l;i++){
        const int code=key[i];
        int low=code&emask,high=code^low;
        compatible[i]=all;
        for(int j=i+1;j<l;j++){
            int b=key[j]&emask,h=key[j]^b;
            // On the positive orthant a longer interval cannot have a shorter path.
            if(((low&b)==low&&(high&h)==h)||((low&b)==b&&(high&h)==high))
                compatible[i]^=Bits(1)<<j;
        }
        for(int j=0;j<dim;j++)normals[i][j]=((code>>j)&1)*(j<m?1:-1);
    }
    roots.clear();
    search(all,0);
    it->second.assign(roots.begin(),roots.end());
    return it->second;
}
struct Pair {
    int near,far,path,nodes;
};
inline bool connected(int *edges,int nbits){
    int seen=1,prev=0;
    while(seen!=prev){
        int pending=seen^prev;
        prev=seen;
        while(pending){
            seen|=edges[__builtin_ctz(pending)];
            pending&=pending-1;
        }
    }
    return seen+1==(1<<nbits);
}
void scan(int idx,int t,const Word& masks,int sym){
    int path[N]{},lca[N][N]{},child[N]{},inner=0;
    for(int q=0;q<t;q++){
        if(q>0&&(masks[q]&1))inner|=masks[q];
        for(int i=0;i<n;i++)if(masks[q]>>i&1)
            for(int j=0;j<n;j++)if(masks[q]>>j&1)lca[i][j]=q;
        for(int k=1;k<=q;k++)if((masks[q]&masks[k])==masks[q])path[q]|=1<<(k-1);
        if(q){
            int a=0;
            for(int k=1;k<q;k++)if((masks[q]&masks[k])==masks[q])a=k;
            child[a]|=1<<q;
        }
    }
    if(!inner)return;
    stats[0]++;
    // All near ranks at q are maxima of energies in two different children.
    // If q contains leaf 0, thermal ties also allow each non-axis child.
    vector<Pair> groups;
    for(int q=1;q<t;q++){
        int node=q;
        for(int a=q-1;a>=0;a--)if((masks[q]&masks[a])==masks[q]){
            groups.push_back({q,masks[a]^masks[node],path[q]^path[a],a});
            node=a;
        }
    }
    Word sub[N]{};
    int arity[N]{};
    for(int q=1;q<t;q++){
        int leaves=masks[q];
        for(int k=q+1;k<t;k++)if(child[q]>>k&1){
            sub[q][arity[q]++]=masks[k];
            leaves^=masks[k];
        }
        while(leaves){
            sub[q][arity[q]++]=leaves&-leaves;
            leaves&=leaves-1;
        }
        assert(arity[q]>=2);
    }
    Key key;
    key.reserve(R+1);
    memo.clear();
    for(const Order& word:orders){
        if(sym&word.violations)continue;
        stats[1]++;
        const auto& a=word.value;
        int m=word.m;
        bool moving=false;
        for(int k=inner;k;k&=k-1)moving|=a[__builtin_ctz(k)]!=0;
        if(!moving)continue;
        stats[2]++;
        auto levels=[&](int mask){
            int val=0;
            for(;mask;mask&=mask-1)val|=1<<a[__builtin_ctz(mask)];
            return val;
        };
        int near[N]{};
        for(int q=1;q<t;q++){
            int ranks=0,possible=0;
            for(int i=0;i<arity[q];i++){
                int v=sub[q][i],u=levels(v);
                if((masks[q]&1)&&!(v&1))possible|=u;
                if(ranks)possible|=(u&-int(ranks&-ranks))|(ranks&-int(u&-u));
                ranks|=u;
            }
            near[q]=possible;
        }
        int E[N]{},L[N]{},covered=0,hits=0;
        key.clear();
        for(auto [q,f,z,parent]:groups){
            int low=near[q],high=levels(f);
            if(!low||high<(low&-low)*2)continue;
            int used=0;
            for(int b=low;b;b&=b-1){
                int k=b&-b,r=__builtin_ctz(k);
                int greater=high&-(k<<1);
                if(!greater)break;
                E[r]|=greater;
                for(int v=greater;v;v&=v-1){
                    int s=__builtin_ctz(v);
                    E[s]|=k;
                    key.push_back(uint16_t(((1<<s)-k)|(z<<m)));
                }
                used|=k|greater;
            }
            if(used){
                covered|=used;
                hits|=(1<<q)|(1<<parent);
                L[q]|=1<<parent;
                L[parent]|=1<<q;
            }
        }
        if(int(key.size())<m+t-2 || covered+1!=(1<<(m+1)) || hits+1!=(1<<t))continue;
        stats[3]++;
        if(!connected(E,m+1)||!connected(L,t))continue;
        stats[4]++;
        key.push_back(uint16_t(m));
        const auto& ans=solve(key,m,t);
        stats[7]+=ans.size();
        for(auto& u:ans){
            Word x{},y{},level{};
            for(int j=1;j<=m;j++)level[j]=level[j-1]+u[j-1];
            for(int i=0;i<n;i++)x[i]=level[a[i]];
            for(int j=1;j<t;j++)for(int v=path[j];v;v&=v-1)y[j]+=u[m+__builtin_ctz(v)];
            int offset=1000000000;
            for(int i=1;i<n;i++)offset=min(offset,x[i]+y[lca[0][i]]);
            for(int j=0;j<t;j++)y[j]-=offset;
            int possible=0;
            for(int i=1;i<n;i++)possible+=(y[lca[0][i]]>0&&(x[0]||x[i]));
            if(!possible)continue;
            stats[8]++;
            stats[9]+=possible;
            cout<<idx;
            for(int i=0;i<n;i++)cout<<' '<<x[i];
            for(int j=0;j<t;j++)cout<<' '<<y[j];
            cout<<'\n';
        }
    }
}
int main(){
    ios::sync_with_stdio(false);
    cin.tie(nullptr);
    int h;
    cin>>n>>h;
    assert(4<=n&&n<=8);
    for(int m=1;m<n;m++){Order a;a.m=m;generate(0,0,a);}
    for(int j=0;j<h;j++){
        int idx,t,sym;
        Word masks{};
        cin>>idx>>t>>sym;
        assert(1<=t&&t<n);
        for(int k=0;k<t;k++)cin>>masks[k];
        assert(cin.good());
        scan(idx,t,masks,sym);
        if((j+1)%40==0)cerr<<"shapes "<<j+1<<"/"<<h<<" systems "<<stats[5]
             <<" calls "<<stats[6]<<" raw "<<stats[8]<<" sec "<<double(clock())/CLOCKS_PER_SEC<<endl;
    }
    cerr<<"done "<<n<<" "<<h<<" "<<orders.size();
    for(Z q:stats)cerr<<" "<<q;
    cerr<<endl;
}
