// Exact double description followed by a pulling triangulation. d<=8.
// g++ -O3 -std=c++17 src/v4fan.cpp -o build/v4fan
#include <bits/stdc++.h>
using namespace std;
using I=long long;
using U=__uint128_t;
const int MAXD=10;
using V=array<int,MAXD>;
int d,full,np,weight;
string name;
vector<vector<V>> supports;
I countleaves,detmax,raymax,maxnr;
long double vol;
set<V> distinct;
uint64_t hashcode;
struct Ray{V v; U on;};
struct Cone{
    vector<Ray> r;
    int f=0;
};
using Face=vector<int>;
inline int dot(const V&a,const V&b){
    int v=0;for(int j=0;j<d;j++)v+=a[j]*b[j];return v;
}
inline V sub(const V&a,const V&b){
    V u{};for(int j=0;j<d;j++)u[j]=a[j]-b[j];return u;
}
bool impose(Cone &c,const V &a){
    vector<int> w,neg,pos;
    for(int i=0;i<(int)c.r.size();i++){
        int s=dot(c.r[i].v,a);
        w.push_back(s);
        if(s<0)neg.push_back(i);
        if(s>0)pos.push_back(i);
    }
    if(neg.empty())return true;
    if(pos.empty())return false;
    assert(c.f<127);
    U mask=U(1)<<c.f++;
    vector<Ray> out;
    for(int i=0;i<(int)c.r.size();i++)if(w[i]>=0)out.push_back({c.r[i].v,c.r[i].on|(w[i]?0:mask)});
    for(auto i:neg)for(auto j:pos){
        U both=c.r[i].on&c.r[j].on;
        bool edge=true;
        for(int k=0;k<(int)c.r.size();k++)if(i!=k&&j!=k&&(both&c.r[k].on)==both){edge=false;break;}
        if(!edge)continue;
        V v{};int f=0;
        for(int k=0;k<d;k++){
            I a=I(w[j])*c.r[i].v[k]-I(w[i])*c.r[j].v[k];
            assert(abs(a)<1000000);
            v[k]=a;f=gcd(f,v[k]);
        }
        for(int k=0;k<d;k++)v[k]/=f;
        out.push_back({v,both|mask});
    }
    c.r.swap(out);return true;
}
I determinant(const Cone&c,const Face&idx){
    assert(int(idx.size())==d);
    I a[MAXD][MAXD],p=1;
    for(int j=0;j<d;j++)for(int k=0;k<d;k++)a[j][k]=c.r[idx[j]].v[k];
    for(int i=0;i<d-1;i++){
        int j=i;while(j<d&&!a[j][i])j++;
        assert(j<d);
        if(j!=i)swap(a[i],a[j]);
        for(j=i+1;j<d;j++)for(int k=i+1;k<d;k++){
            __int128 x=(__int128)a[j][k]*a[i][i]-(__int128)a[j][i]*a[i][k];
            assert(x%p==0&&x/p<LLONG_MAX&&x/p>LLONG_MIN);
            a[j][k]=I(x/p);
        }
        p=a[i][i];
    }
    assert(a[d-1][d-1]);
    return abs(a[d-1][d-1]);
}
ofstream coneout;
void emit(const Cone&c,const Face&idx){
    I det=determinant(c,idx);
    ++countleaves;detmax=max(detmax,det);
    long double cell=det;
    if(coneout.is_open())coneout<<name<<" "<<det;
    for(int j:idx){
        auto &v=c.r[j].v;
        I norm=0;
        for(int k=0;k<d;k++){
            norm+=abs(v[k]);
            hashcode=(hashcode^uint64_t(v[k]))*1099511628211ULL;
            if(coneout.is_open())coneout<<" "<<v[k];
        }
        raymax=max(raymax,norm);
        cell/=norm;distinct.insert(v);
    }
    if(coneout.is_open())coneout<<"\n";
    vol+=cell;
}
void triangulate(const Cone&c,Face &idx,const Face &g){
    int dim=d-int(idx.size());
    assert(int(g.size())>=dim);
    if((int)g.size()==dim){
        idx.insert(idx.end(),g.begin(),g.end());
        emit(c,idx);idx.resize(d-dim);return;
    }
    // Facets of g not containing its first ray, by maximal proper incidence.
    vector<Face> facets;
    for(int k=0;k<c.f;k++){
        U z=U(1)<<k;
        if(c.r[g[0]].on&z)continue;
        Face a;
        for(int i:g)if(c.r[i].on&z)a.push_back(i);
        if(int(a.size())<dim-1)continue;
        bool small=false;
        for(auto &v:facets)if(includes(v.begin(),v.end(),a.begin(),a.end())){small=true;break;}
        if(small)continue;
        facets.erase(remove_if(facets.begin(),facets.end(),[&](const Face&v){
            return includes(a.begin(),a.end(),v.begin(),v.end());}),facets.end());
        facets.push_back(move(a));
    }
    assert(!facets.empty());
    idx.push_back(g[0]);
    for(auto &f:facets)triangulate(c,idx,f);
    idx.pop_back();
}
void solve(const Cone&c,int stage){
    for(int t=stage;t<np;t++){
        auto &m=supports[t];int n=m.size();
        vector<int> keep;
        for(int i=0;i<n;i++){
            bool discard=false;
            for(int j=0;j<n;j++)if(i!=j){
                V w=sub(m[i],m[j]);bool ok=true;
                for(auto &r:c.r)if(dot(r.v,w)<0){ok=false;break;}
                if(ok){discard=true;break;}
            }
            if(!discard)keep.push_back(i);
        }
        assert(!keep.empty());
        if(keep.size()==1)continue;
        for(int i:keep){
            Cone child=c;
            bool ok=true;
            for(int j:keep)if(i!=j&&!impose(child,sub(m[j],m[i]))){ok=false;break;}
            if(ok)solve(child,t+1);
        }
        return;
    }
    Face idx,g;
    maxnr=max(maxnr,I(c.r.size()));
    // Prefer a ray incident on many faces.
    for(int j=0;j<(int)c.r.size();j++)g.push_back(j);
    auto score=[&](int i){U u=c.r[i].on;return __builtin_popcountll(u)+__builtin_popcountll(u>>64);};
    stable_sort(g.begin(),g.end(),[&](int i,int j){return score(i)>score(j);});
    // Keep g sorted with respect to indices used by std::includes.
    Cone b=c;
    for(int j=0;j<(int)g.size();j++)b.r[j]=c.r[g[j]];
    iota(g.begin(),g.end(),0);
    triangulate(b,idx,g);
}
int main(int argc,char**argv){
    int job=-1;ofstream rays;
    if(argc>3)rays.open(argv[3]);
    if(argc>4)coneout.open(argv[4]);
    while(cin>>name>>weight>>d>>full>>np){
        supports.assign(np,{});
        for(auto &s:supports){
            int n;cin>>n;s.resize(n);
            for(auto &a:s)for(int j=0;j<d;j++)cin>>a[j];
        }
        ++job;
        if(argc>2&&job%atoi(argv[1])!=atoi(argv[2]))continue;
        distinct.clear();countleaves=0;vol=0;detmax=raymax=maxnr=0;hashcode=14695981039346656037ULL;
        for(int bits=0;bits<(1<<full);bits++){
            Cone c;c.f=d;
            for(int j=0;j<d;j++){
                V v{};v[j]=((bits>>j)&1)?-1:1;
                c.r.push_back({v,((U(1)<<d)-1)^(U(1)<<j)});
            }
            solve(c,0);
        }
        assert(fabsl(vol-(1<<full))<1e-9L);
        cout<<name<<" "<<weight<<" "<<d<<" "<<countleaves<<" "<<distinct.size()<<" "<<detmax<<" "<<raymax<<" "<<hashcode<<" "<<setprecision(15)<<double(vol)<<" "<<maxnr<<endl;
        if(rays)for(auto &r:distinct){
            rays<<name;
            for(int j=0;j<d;j++)rays<<" "<<r[j];
            rays<<"\n";
        }
    }
}
