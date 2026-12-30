// Rank-one intersections of active angular and energy differences, n <= 7.
// No floating point numbers or solver tolerances are used.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <ctime>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <vector>
using namespace std;
using Z=long long;
constexpr int N=7,M=11;
using Vec=array<Z,M>;
using Word=array<int,N>;
struct System {
    int r=0;
    Vec a[M];
    int p[M];
};
int dim,et;
Z visited=0;
vector<Vec> rows;
set<Vec> sols;
System level[M+1];
void clean(Vec &v){
    Z g=0;
    for(int i=0;i<dim;i++) g=gcd(g,v[i]);
    if(g>1) for(int i=0;i<dim;i++) v[i]/=g;
}
bool mixed(const Vec& v) {
    bool pos=false,neg=false;
    for(int i=0;i<dim;i++){
        if(v[i]>0) pos=true;
        if(v[i]<0) neg=true;
    }
    return pos&&neg;
}
void sub(Vec& x,const Vec& y,int p){
    if(!x[p])return;
    Z a=y[p],b=x[p],g=gcd(a,b);
    a/=g;b/=g;
    for(int i=0;i<dim;i++){
        assert(abs(x[i])<10000000&&abs(y[i])<10000000);
        x[i]=a*x[i]-b*y[i];
    }
    clean(x);
}
void search1(int i,int r){
    const System& A=level[r];
    visited++;
    if(r==dim-1){
        int j=0;
        for(;j<dim;j++){
            bool used=false;
            for(int l=0;l<r;l++)if(A.p[l]==j)used=true;
            if(!used)break;
        }
        assert(j<dim);
        Vec v{};
        v[j]=1;
        for(int l=0;l<r;l++){
            Z a=A.a[l][A.p[l]],b=A.a[l][j];
            assert(a*b<0);
            Z m=abs(a)/gcd(a,v[j]*b);
            for(int z=0;z<dim;z++)v[z]*=m;
            v[A.p[l]]=-v[j]*b/a;
        }
        clean(v);
        sols.insert(v);
        return;
    }
    System& B=level[r+1];
    for(int k=i;k+(dim-1-r)<=(int)rows.size();k++){
        Vec v=rows[k];
        for(int l=0;l<r;l++)sub(v,A.a[l],A.p[l]);
        if(!mixed(v))continue;
        int pivot=0;
        while(!v[pivot])pivot++;
        bool valid=true;
        for(int l=0;l<r;l++){
            B.p[l]=A.p[l];
            B.a[l]=A.a[l];
            if(B.a[l][pivot]){
                sub(B.a[l],v,pivot);
                if(!mixed(B.a[l])){valid=false;break;}
            }
        }
        if(!valid)continue;
        B.a[r]=v;B.p[r]=pivot;
        search1(k+1,r+1);
    }
}
using Key=vector<int>;
map<Key,vector<Vec>> memo;
const vector<Vec>& solutions(Key& ids,int m,int nl){
    sort(ids.begin(),ids.end());
    ids.erase(unique(ids.begin(),ids.end()),ids.end());
    dim=m+nl;
    ids.push_back(-dim);
    ids.push_back(-m);
    auto [it,created]=memo.try_emplace(ids);
    if(!created)return it->second;
    rows.clear();
    for(int code:ids)if(code>=0){
        Vec v{};
        for(int i=0;i<dim;i++)
            if(code&(1<<i))v[i]=(i<m?1:-1);
        rows.push_back(v);
    }
    sols.clear();
    search1(0,0);
    it->second.assign(sols.begin(),sols.end());
    return it->second;
}
vector<Word> orders;
int n;
void generate(int m,int i,Word a,int used){
    if(i==n){
        if(used+1==1<<(m+1))orders.push_back(a);
        return;
    }
    if(m+1-__builtin_popcount(used)>n-i)return;
    for(int x=0;x<=m;x++){
        a[i]=x;
        generate(m,i+1,a,used|(1<<x));
    }
}
struct Triple{int i,j,k,branch;};
Z count0=0,count1=0,count2=0,count3=0;
void scan(int idx,int t,const Word& mask){
    if(t<2)return;
    int lca[N][N]{},arms[N]{},path[N]{};
    for(int q=0;q<t;q++){
        for(int i=0;i<n;i++)if(mask[q]>>i&1)
            for(int j=0;j<n;j++)if(mask[q]>>j&1)lca[i][j]=q;
        for(int l=1;l<=q;l++)if((mask[q]&mask[l])==mask[q])path[q]|=1<<(l-1);
    }
    bool possible=false;
    for(int j=1;j<n;j++){
        arms[j]=path[lca[0][j]];
        possible|=arms[j]!=0;
    }
    if(!possible)return;
    vector<Triple> triples,thermal;
    for(int i=0;i<n;i++)for(int j=0;j<i;j++)for(int k=0;k<n;k++){
        if(k==i||k==j)continue;
        if(lca[i][j]>lca[i][k] && lca[i][k]==lca[j][k]){
            int key=path[lca[i][j]]^path[lca[i][k]];
            triples.push_back({i,j,k,key});
        }
    }
    for(int i=1;i<n;i++) for(int j=1;j<n;j++) if(lca[0][i]>lca[0][j]){
        thermal.push_back({i,i,j,arms[i]^arms[j]});
    }
    vector<int> ids;
    ids.reserve(60);
    for(const auto& a:orders){
        int m=*max_element(a.begin(),a.begin()+n);
        int npar=m+t-1;
        assert(npar<=M);
        count0++;
        bool moving=false;
        for(int i=1;i<n;i++) if(arms[i]&&(a[0]||a[i])) moving=true;
        if(!moving)continue;
        ids.clear();
        int covered=0;
        auto add=[&](const Triple& r){
            int hi=a[r.k],lo=max(a[r.i],a[r.j]);
            if(hi>lo) {
                int bits=(1<<hi)-(1<<lo)+(r.branch<<m);
                covered|=bits;
                ids.push_back(bits);
            }
        };
        for(auto q:triples)add(q);
        for(auto q:thermal)add(q);
        if(covered+1!=1<<npar ||(int)ids.size()<npar-1)continue;
        count1++;
        auto& sols0=solutions(ids,m,t-1);
        count2+=sols0.size();
        for(const auto& u:sols0){
            Word x{},y{};
            for(int i=0;i<n;i++)
                x[i]=accumulate(u.begin(),u.begin()+a[i],0LL);
            for(int j=1;j<t;j++)
                for(int z=1;z<=j;z++)if((path[j]>>(z-1))&1)y[j]+=u[z-1+m];
            int start=1000000000;
            for(int i=1;i<n;i++)start=min(start,x[i]+y[lca[0][i]]);
            for(int j=0;j<t;j++)y[j]-=start;
            bool ok=false;
            for(int i=1;i<n;i++)if(y[lca[0][i]]>0&&(x[0]||x[i]))ok=true;
            if(!ok)continue;
            count3++;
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
    assert(3<=n && n<=N);
    for(int m=1;m<n;m++)generate(m,0,Word{},0);
    for(int j=0;j<h;j++){
        int t;
        Word masks{};
        cin>>t;
        for(int i=0;i<t;i++)cin>>masks[i];
        scan(j,t,masks);
        if(j%100==0)cerr<<"shape "<<j<<"/"<<h<<" orders "<<count0<<" filtered "<<count1
          <<" memo "<<memo.size()<<" searched "<<visited<<" candidates "<<count2<<" kept "<<count3<<endl;
    }
    cerr<<"done "<<n<<" "<<h<<" "<<orders.size()<<" "<<count0<<" "<<count1
           <<" "<<memo.size()<<" "<<visited<<" "<<count2<<" "<<count3<<endl;
}
