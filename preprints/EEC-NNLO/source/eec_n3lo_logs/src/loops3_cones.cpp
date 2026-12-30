// Three-loop residual cones. A cone uses at most 12 lengths and 7 exterior coordinates.
#include <algorithm>
#include <array>
#include <cstdint>
#include <numeric>
#include <vector>
#include <map>
#include <set>
#include <iostream>
#include <cassert>
#include <ctime>
#include <tuple>
#ifdef NDEBUG
#error "Assertions are required"
#endif
#include <climits>
using namespace std;
using ll=long long;
using u64=uint64_t;
constexpr int DIM=20, B=14;
using V=array<int,DIM>;
struct Face{
    u64 z[B]{};
    void add(int i) {assert(i<B*64); z[i/64]|=1ULL<<(i%64);}
};
struct Ray {
    Face f;
    V v{};
    int h[32]{};
};
struct Wall{
    int code,mask;
    int on(const Ray& q,int n)const{
        int s=q.v[n]+q.h[mask];
        for(int a=code;a;a&=a-1)s-=q.v[__builtin_ctz(a)];
        return s;
    }
};
struct DS{
    int a[16];
    DS(){iota(a,a+16,0);}
    int get(int x){while(a[x]!=x)x=a[x];return x;}
    int join(int x,int y){
        x=get(x);y=get(y);
        if(x==y)return 0;a[x]=y;return 1;
    }
};
int pc(int a){return __builtin_popcount(a);}
int ip(const V& a,const V& b,int n){
    int t=0;for(int i=0;i<n;i++)t+=a[i]*b[i];return t;
}
int high(int mask,const V& v){
    int s=0;
    for(int p=mask;p;p&=p-1)s+=v[__builtin_ctz(p)];
    return s;
}
struct Block{
    int m,l;
    vector<int> trees;
    vector<Wall> forests;
    vector<pair<int,int>> facets;
    void build(){
        for(int a=1;a+1<(1<<m);a++){
            int u=-1;
            for(int t:trees)u=max(u,pc(t&a));
            DS ds;
            int r=0,x=-1;
            for(int t:trees)if(pc(t&a)==u){
                if(x==-1)x=t;
                else if(pc(t^x)==2){
                    int y=t^x;
                    r+=ds.join(__builtin_ctz(y),__builtin_ctz(y&(y-1)));
                }
            }
            if(r==m-2)facets.emplace_back(a,u);
        }
    }
};
struct Chart{
    int n,k;
    array<vector<V>,32> forms;
    vector<V> ray;
    vector<array<int,32>> ext;
    u64 groups=0;
    int shift=0,free=0;
    int ids[32]{};
    void read(){
        int count;
        cin>>k>>n>>count;
        for(int m=0;m<32;m++){
            int len;cin>>len;
            forms[m].resize(len);
            for(auto& v:forms[m])for(int j=0;j<n;j++)cin>>v[j];
        }
        map<vector<V>,int> seen;
        for(int m=0;m<32;m++){
            if(forms[m].size()<2)continue;
            if(!seen.count(forms[m])){
                free++;
                groups|=1ULL<<shift;
                seen[forms[m]]=shift;
                shift+=4;
            }
            ids[m]=seen.at(forms[m]);
        }
        assert(shift<64);
        for(int k=0;k<count;k++){
            V q{};
            for(int i=0;i<n;i++)cin>>q[i];
            ray.push_back(q);
        }
    }
    void labels(Ray& q)const{
        for(int a=0;a<32;a++)if(!forms[a].empty()){
            int r=INT_MAX;
            for(auto& v:forms[a])r=min(r,ip(v,q.v,n));
            q.h[a]=r;
        }
    }
    void fill(Ray& q)const{
        for(int i=0;i<n;i++)if(!q.v[i])q.f.add(64+i);
        for(int a=0;a<32;a++)if(forms[a].size()>=2){
            for(int i=0;i<(int)forms[a].size();i++)
                if(q.h[a]==ip(forms[a][i],q.v,n))q.f.add(ids[a]+i);
        }
    }
};
array<Chart,5> charts;
struct Scan{
    const Chart& X;
    const Block& G;
    int n,col,step,tw0,tw1;
    unsigned long long trials=0,tests=0;
    int peak=0;
    Scan(const Chart& c,const Block& g):X(c),G(g){
        n=X.n+G.m;
        col=n+1+X.free;
        assert(n<DIM);
    }
    bool adj(const vector<Ray>& R,int i,int j,Face& f,int nwords){
        u64 q=(R[i].f.z[0]&R[j].f.z[0]);
        if(((q|(q>>1)|(q>>2)|(q>>3))&X.groups)!=X.groups)return false;
        f.z[0]=q;
        int count=__builtin_popcountll(q);
        for(int w=1;w<nwords;w++){
            f.z[w]=R[i].f.z[w]&R[j].f.z[w];
            count+=__builtin_popcountll(f.z[w]);
        }
        if(count<col-2)return false;
        bool ok=false;
        for(int w=tw0;w<tw1;w++)if(f.z[w]){ok=true;break;}
        if(!ok)return false;
        tests++;
        for(int k=0;k<(int)R.size();k++){
            if(k==i||k==j)continue;
            int t=tw0;
            for(;t<nwords;t++)if(f.z[t]&~R[k].f.z[t])break;
            if(t==nwords && !(f.z[0]&~R[k].f.z[0]) && !(f.z[1]&~R[k].f.z[1]))return false;
        }
        return true;
    }
    vector<Ray> solve(int mode=0){
        vector<Wall> walls=G.forests;
        sort(walls.begin(),walls.end(),[](Wall a,Wall b){return a.mask>b.mask;});
        int anchor=walls.front().code, group=walls.front().mask;
        for(auto& e:walls)e.code<<=X.n;
        vector<Ray> R;
        tw0=2;tw1=tw0+(G.trees.size()+63)/64;
        step=tw1*64;
        auto add=[&](int mask,int u,int c,V x){
            Ray z;
            z.v=x;
            X.labels(z);X.fill(z);
            int t0=c+u+z.h[group]-pc(mask&anchor);
            for(int i=0;i<G.m;i++)z.v[i+X.n]=t0+((mask>>i)&1);
            z.v[n]=u+G.l*t0;
            for(int j=0;j<(int)G.trees.size();j++)if(pc(mask&G.trees[j])==u)z.f.add(tw0*64+j);
            if(!c)z.f.add(step);
            R.push_back(z);
        };
        for(auto& x:X.ray)add(0,0,0,x);
        for(auto [m,u]:G.facets)add(m,u,0,V{});
        add(0,0,-1,V{});
        step++;
        walls.erase(walls.begin());
        while(!walls.empty()){
            int nr=R.size();
            peak=max(peak,nr);
            ll best=LLONG_MAX;
            int choice=-1;
            vector<int> c(nr),val;
            for(int p=0;p<(int)walls.size() && walls[p].mask==walls.front().mask;p++){
                int neg=0,pos=0;
                for(int i=0;i<nr;i++){
                    int v=c[i]=walls[p].on(R[i],n);
                    neg+=v<0;pos+=v>0;
                }
                if(!neg){
                    bool next=walls.size()==1 || (p==0 && walls[0].mask!=walls[1].mask);
                    walls.erase(walls.begin()+p);p--;if(next)break;continue;
                }
                ll cost=mode==0?ll(neg+pos)*(nr+1)-neg:ll(neg)*pos*(nr+1)-neg;
                if(cost<best){best=cost;choice=p;val=c;}
            }
            if(choice<0)continue;
            vector<int> pos,neg;
            for(int i=0;i<nr;i++){
                if(val[i]>0)pos.push_back(i);
                if(val[i]<0)neg.push_back(i);
            }
            int nw=(step+63)/64;
            vector<Ray> out;
            trials+=ll(pos.size())*neg.size();
            for(int i:neg)for(int j:pos){
                Ray q;
                if(!adj(R,i,j,q.f,nw))continue;
                q.f.add(step);
                ll g=0,v[DIM]{};
                for(int k=0;k<=n;k++){
                    v[k]=ll(val[j])*R[i].v[k]-ll(val[i])*R[j].v[k];
                    g=gcd(g,v[k]);
                }
                assert(g);
                for(int k=0;k<=n;k++){
                    assert(abs(v[k]/g)<1000000);
                    q.v[k]=v[k]/g;
                }
                X.labels(q);
                out.push_back(q);
            }
            for(int i=0;i<nr;i++)if(val[i]>=0){
                if(!val[i])R[i].f.add(step);
                out.push_back(R[i]);
            }
            step++;R.swap(out);
            walls.erase(walls.begin()+choice);
        }
        return R;
    }
};

struct Exact {
    V row[DIM]{};
    int rk=0;
    void insert(V r,int end){
        for(int i=0;i<end;i++)if(r[i]){
            if(!row[i][i]){row[i]=r;rk++;return;}
            ll a=row[i][i],b=r[i],g=0,v[DIM]{};
            r[i]=0;
            for(int k=i+1;k<end;k++){
                v[k]=a*r[k]-b*row[i][k];g=gcd(g,v[k]);
            }
            if(!g)return;
            for(int k=i+1;k<end;k++){
                assert(abs(v[k]/g)<1000000000);
                r[k]=v[k]/g;
            }
        }
    }
};
bool fixed_block(const Chart& c,const Block& g,const Ray& y){
    int n=c.n+g.m;
    Exact e;
    auto add=[&](int supp){
        V q{}; q[g.m]=-1;
        for(int t=supp;t;t&=t-1)q[__builtin_ctz(t)]=1;
        e.insert(q,g.m+1);
    };
    bool active=false;
    for(int t:g.trees){
        int v=y.v[n]-high(t<<c.n,y.v);assert(v>=0);
        if(!v){active=true;add(t);}
    }
    assert(active);
    for(auto q:g.forests){
        int s=y.v[n]+y.h[q.mask]-high(q.code<<c.n,y.v);assert(s>=0);
        if(!s)add(q.code);
    }
    return e.rk==g.m+1;
}
int main(int argc,char**argv){
    ios::sync_with_stdio(false);cin.tie(nullptr);
    for(auto& x:charts)x.read();
    int m,l,nt,nf,nconfig,id=0;
    while(cin>>m>>l>>nt>>nf>>nconfig){
        Block g{m,l};g.trees.resize(nt);g.forests.resize(nf);
        for(int& v:g.trees)cin>>v;
        for(auto& w:g.forests)cin>>w.code>>w.mask;
        g.build();
        auto original=g.forests;
        ll stats[8]{};
        for(int k=0;k<nconfig;k++){
            int loc[5];
            for(int& s:loc)cin>>s;
            assert(cin.good());
            int lut[32]{};
            for(int x=1;x<32;x++)for(int j=0;j<5;j++)
                if(loc[j] && ((x>>(loc[j]-1))&1))lut[x]|=1<<j;
            g.forests.clear();
            for(auto v:original)if(pc(lut[v.mask])>1)g.forests.push_back({v.code,lut[v.mask]});
            assert(!g.forests.empty());
            for(auto& c:charts){
                Scan run(c,g);
                auto rays=run.solve();
                stats[0]++;
                stats[1]+=rays.size();stats[2]=max(stats[2],ll(run.peak));stats[3]+=run.trials;stats[4]+=run.tests;
                for(auto& z:rays){
                    if(!(z.v[0]||z.v[1]) || !(z.v[2]||(c.k==3&&z.v[5])))continue;
                    stats[5]++;
                    if(z.h[31] || *min_element(z.v.begin()+c.n,z.v.begin()+c.n+m)<0)continue;
                    stats[6]++;
                    if(!fixed_block(c,g,z))continue;
                    stats[7]++;
                    cout<<"R "<<id<<" "<<k<<" "<<c.k;
                    for(int j=0;j<=m+c.n;j++)cout<<" "<<z.v[j];
                    cout<<"\n";
                }
            }
        }
        cout<<"S "<<id;for(ll v:stats)cout<<" "<<v;cout<<endl;
        cerr<<"block "<<id<<" m="<<m<<" cases="<<stats[0]<<" peak="<<stats[2]
            <<" kept="<<stats[7]<<" time="<<double(clock())/CLOCKS_PER_SEC<<endl;
        id++;
    }
    return 0;
}
