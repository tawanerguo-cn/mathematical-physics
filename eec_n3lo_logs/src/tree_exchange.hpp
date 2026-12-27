#pragma once
// Second pass. Enumerate only pairs of rooted binary trees whose linear
// equations can span all external orders, then test the actual tree exchange
// equations (no artificial comparisons of unrelated equal angular heights).
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <map>
#include <set>
#include <vector>
using namespace std;
using Z=long long;
constexpr int N=8,H=24,Q=2147483647;
using Row=array<int,H>;
using Word=array<int,N>;
using Group=vector<int>;
int n,m,nv;
int e[N],z[N][N],node[N][N];
const int M=1<<N;
struct Edge {
    int a,b,k,weight;
};
vector<Edge> active[M];
using Tree=vector<int>;
map<int,vector<Tree>> lists;
const vector<Tree>& trees(int mask){
    auto [it,ok]=lists.try_emplace(mask);
    auto &res=it->second;
    if(!ok)return res;
    if(!(mask&(mask-1)))res.push_back({});
    else {
        int low=mask&(-mask);
        for(int a=(mask-1)&mask;a;a=(a-1)&mask)if(a&low){
            int b=mask^a;
            for(auto &l:trees(a))for(auto &r:trees(b)){
                auto v=l;
                v.insert(v.end(),r.begin(),r.end());
                if(mask!=m)v.push_back(mask);
                sort(v.begin(),v.end());
                res.push_back(move(v));
            }
        }
    }
    return res;
}
int inv(int x){
    if(x==1)return 1;
    Z a=x,y=1;
    for(int q=Q-2;q;q/=2){
        if(q&1)y=y*a%Q;
        a=a*a%Q;
    }
    return int(y);
}
inline int norm(Z x){x%=Q;return int(x<0?x+Q:x);}
struct Basis {
    int r=0;
    Row a[H]{};
    bool add(Row v,int d){
        for(int i=0;i<d;i++){
            int q=v[i];if(!q)continue;
            if(a[i][i]){
                for(int j=i+1;j<d;j++)if(a[i][j])v[j]=norm(v[j]-Z(q)*a[i][j]);
                v[i]=0;
            }else{
                int g=inv(q);
                for(int j=i;j<d;j++)v[j]=norm(Z(g)*v[j]);
                for(int j=0;j<i;j++)if(a[j][i]){
                    int t=a[j][i];
                    for(int k=i;k<d;k++)if(v[k])a[j][k]=norm(a[j][k]-Z(t)*v[k]);
                }
                a[i]=v;
                r++;
                return true;
            }
        }
        return false;
    }
    vector<int> signature(int d)const {
        vector<int> v;
        for(int i=0;i<d;i++)if(a[i][i]){
            v.insert(v.end(),a[i].begin(),a[i].begin()+d);
        }
        return v;
    }
    void absorb(const Basis& b,int d){
        for(int i=0;i<d;i++)if(b.a[i][i])add(b.a[i],d);
    }
};
struct UF{
    int a[N];
    UF(){iota(a,a+N,0);}
    int find(int i){return i==a[i]?i:a[i]=find(a[i]);}
    bool link(int i,int j){
        i=find(i);j=find(j);
        if(i==j)return false;
        a[i]=j;
        return true;
    }
};
using IdMap=map<vector<int>,int>;
vector<Row> need[M];
int value[M];
Basis shared;
void prepare(bool total=false){
    for(int i=0;i<M;i++){
        need[i].clear();active[i].clear();
    }
    shared=Basis{};
    map<int,int> sets;
    nv=n;
    for(int i=0;i<n;i++)for(int j=0;j<i;j++){
        int mask=1<<i;
        for(int k=0;k<n;k++)if(k!=i&&z[i][k]>=z[i][j])mask|=1<<k;
        if(!sets.count(mask))sets.emplace(mask,nv++);
        node[i][j]=node[j][i]=sets.at(mask);
    }
    assert(nv<=2*n-1);
    for(int i=0;i<n;i++){
        if(!e[i]){
            Row v{};v[i]=1;
            shared.add(v,nv);
        }
        if(i&&e[i]+z[0][i]==0){
            Row v{};v[i]=v[node[i][0]]=1;
            shared.add(v,nv);
            active[0].push_back({0,i,-1,-e[i]});
        }
    }
    for(int l=1;l<m+int(total);l++)if(__builtin_popcount(l)>=2){
        int val=1000000;
        Row first{};
        for(int i=0;i<n;i++)if(l>>i&1) for(int j=0;j<i;j++)if(l>>j&1){
            int q=e[i]+e[j]+z[i][j];
            if(q>val)continue;
            Row w{};w[i]=w[j]=w[node[i][j]]=1;
            if(q<val){
                active[l].clear();need[l].clear();
                val=q;first=w;
            }else{
                for(int a=0;a<nv;a++)w[a]=norm(w[a]-first[a]);
                need[l].push_back(w);
            }
            value[l]=val;active[l].push_back({i,j,l,z[i][j]});
        }
    }
}
using Tables=vector<vector<int>>;
struct Part{
    Basis B;
    vector<int> ids;
};
void partition(vector<Part>& out,const vector<Tree>& data){
    IdMap ids;
    for(int i=0;i<(int)data.size();i++){
        Basis b=shared;
        for(auto q:data[i])for(const Row &r:need[q])b.add(r,nv);
        auto [it,added]=ids.emplace(b.signature(nv),out.size());
        if(added)out.push_back({b,{}});
        out[it->second].ids.push_back(i);
    }
    sort(out.begin(),out.end(),[](const Part& a,const Part& b){
        return a.B.r>b.B.r;
    });
}

bool connected(const Tree& v,vector<Edge>& edges){
    edges=active[0];
    for(int a:v)edges.insert(edges.end(),active[a].begin(),active[a].end());
    sort(edges.begin(),edges.end(),[](auto &x,auto &y){return x.weight>y.weight;});
    // Any two children of a given height cluster must be connected at that
    // height or above. Check along one maximum spanning tree instead.
    UF s;
    for(auto &t:edges){
        int x=s.find(t.a),y=s.find(t.b);
        if(x==y)continue;
        for(int i=0;i<n;i++)if(s.find(i)==x)
            for(int j=0;j<n;j++)if(s.find(j)==y)
                if(z[i][j]!=t.weight)return false;
        s.link(x,y);
    }
    for(int i=1;i<n;i++)if(s.find(i)!=s.find(0))return false;
    return true;
}
bool extreme(const Tree& v,vector<Edge>& edges){
    int d=n+1+v.size();
    assert(d<=22);
    const int w=d-1;
    edges.push_back({0,1,-2,z[0][1]});
    sort(edges.begin(),edges.end(),[](auto &x,auto &y){return x.weight>y.weight;});
    int lut[M];
    for(int i=0;i<(int)v.size();i++)lut[v[i]]=n+i;
    auto inc=[&](Row& q,const Edge& x,int sign){
        if(x.k==-2){q[w]+=sign;return;}
        q[x.b]-=sign;
        if(x.k==-1)return;
        q[x.a]-=sign;
        q[lut[x.k]]+=sign;
    };
    Basis B;
    for(int i=0;i<n;i++)if(!e[i]){
        Row a{};a[i]=1;B.add(a,d);
    }
    UF s;
    int path[N][N]{},tree[N]{};
    int nedge=0;
    for(int k=0;k<(int)edges.size();k++){
        Edge x=edges[k];
        int a=s.find(x.a),b=s.find(x.b);
        if(a==b){
            for(int p=path[x.a][x.b];p;p&=p-1){
                int id=__builtin_ctz(p);
                auto &y=edges[tree[id]];
                if(y.weight!=x.weight)continue;
                Row q{};inc(q,x,1);inc(q,y,-1);
                for(int j=0;j<d;j++)q[j]=norm(q[j]);
                B.add(q,d);
                if(B.r==d-1)return true;
            }
        }else{
            for(int i=0;i<n;i++)if(s.find(i)==a)
                for(int j=0;j<n;j++)if(s.find(j)==b)
                    path[i][j]=path[j][i]=path[i][x.a]|path[j][x.b]|(1<<nedge);
            s.link(a,b);tree[nedge++]=k;
        }
    }
    return B.r==d-1;
}
