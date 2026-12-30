// Full share cones for a list of actual cut supports. All variables are integral.
// The active-cap fan and the 33 charts are imported from section 62.
#include "theta6_fan.hpp"
#include <climits>
using namespace th6;
namespace small {
constexpr int DIM=30, WORDS=11;
using V=array<int,DIM>;
using Mask=vector<int>;

struct Face {
    U64 z[WORDS]{};
    void set(int k) {
        assert(k>=0&&k<64*WORDS);
        z[k/64]|=1ULL<<(k%64);
    }
    void clear(int k) {z[k/64]&=~(1ULL<<(k%64));}
    bool includes(const Face& y,int words)const{
        for(int i=0;i<words;i++)if(y.z[i]&~z[i])return false;
        return true;
    }
};
struct Ray {
    V x{};
    Face f;
};
struct DS {
    int p[16];
    DS(){iota(p,p+16,0);}
    int get(int i){return p[i]==i?i:p[i]=get(p[i]);}
    bool join(int i,int j){
        i=get(i);j=get(j);
        if(i==j)return false;
        p[i]=j;
        return true;
    }
};
struct Block {
    int m,l,start,treebit,anchorbit;
    Mask trees;
    vector<pair<int,int>> ff;
    // Each pair is an indicator subset, and the support function of tree complements.
    const vector<pair<int,int>>& initial()const{
        static map<pair<int,Mask>,vector<pair<int,int>>> memo;
        auto [it,created]=memo.try_emplace(make_pair(m,trees));
        auto& ans=it->second;
        if(!created)return ans;
        assert(m<16);
        for(int a=1;a+1<(1<<m);a++){
            int u=0;
            for(int t:trees)u=max(u,ones(a&t));
            int first=-1,rank=0;
            DS link;
            for(int t:trees)if(ones(a&t)==u){
                if(first<0)first=t;
                if(ones(first^t)==2){
                    int h=first^t;
                    rank+=link.join(low(h),low(h&(h-1)));
                }
            }
            if(rank==m-2)ans.emplace_back(a,u);
        }
        assert(!ans.empty());
        return ans;
    }
    int sum(const Ray& r,int code)const{
        int s=0;
        for(int h=code;h;h&=h-1)s+=r.x[start+low(h)];
        return s;
    }
};
struct Problem {
    int n;
    Mask bridges;
    vector<Block> blocks;
    set<int> masks;
    void read(){
        int len;
        cin>>n>>len;
        bridges.resize(len);
        for(int& x:bridges){cin>>x;masks.insert(x);}
        cin>>len;blocks.resize(len);
        for(auto& g:blocks){
            cin>>g.m>>g.l>>len;
            g.trees.resize(len);
            for(int& t:g.trees)cin>>t;
            cin>>len;g.ff.resize(len);
            for(auto& [f,s]:g.ff){cin>>f>>s;masks.insert(s);}
            assert(!g.ff.empty());
            sort(g.ff.begin(),g.ff.end(),[](auto a,auto b){
                return a.second!=b.second?a.second>b.second:a.first<b.first;
            });
        }
        assert(cin.good());
    }
};

struct Forest {
    array<int,6> parent{},root{};
};
const vector<Forest>& forests(int n){
    static vector<Forest> result[7];
    auto& list=result[n];
    if(!list.empty())return list;
    int count=1;
    for(int i=2;i<n;i++)count*=n-2;
    for(int k=0;k<count;k++){
        Forest f;
        int id=k;
        for(int i=2;i<n;i++){
            f.parent[i]=2+id%(n-2);id/=n-2;
        }
        bool ok=true;
        for(int i=2;i<n;i++){
            int t=i;
            for(int j=2;j<n;j++)t=f.parent[t];
            if(t!=f.parent[t])ok=false;
            f.root[i]=t;
        }
        if(ok)list.push_back(f);
    }
    assert(list.size()==(n==5?16:125));
    return list;
}
struct Tests {
    int n;
    const Family& f;
    const Problem& p;
    vector<int> required;
    vector<Mask> groups;
    Tests(int n0,const Family& ext,const Problem& problem):n(n0),f(ext),p(problem){
        for(int m:p.bridges)groups.push_back({m});
        for(auto& g:p.blocks){
            set<int> support;
            for(auto [code,m]:g.ff)support.insert(m);
            groups.emplace_back(support.begin(),support.end());
        }
    }
    bool possible(const Dir& v)const{
        int a=v[0],b=v[1],w=value(f.W,v),q=value(f.QF,v);
        int h[6][6],c[6]{},contact[64]{};
        for(int i=0;i<n;i++){
            c[i]=value(f.c[i],v);
            for(int j=0;j<n;j++)h[i][j]=-100000000;
        }
        for(int m:p.masks){
            int s=minimum(f.upper[m],v);
            for(int i=0;i<n;i++)if(m>>i&1)for(int j=0;j<i;j++)if(m>>j&1)
                h[i][j]=h[j][i]=max(h[i][j],s);
        }
        int used=0;
        for(int j=0;j<2;j++){
            bool witness=(v[j]==0);
            for(int i=2;i<n;i++)if(h[j][i]==v[j]+c[i]){
                witness=true;used|=1<<slot(i,j);
            }
            if(!witness)return false;
        }
        int want=q+a+b+w;
        bool D=false,W=false;
        for(auto& t:forests(n)){
            int score=0,s=0;
            for(int i=2;i<n;i++)if(int j=t.parent[i];j!=i){
                s|=1<<slot(i,j);
                score+=h[i][j]-c[j];
            }
            assert(score<=q);
            if(score==q){D=true;used|=s;}
            if(score+h[0][1]==want){W=true;used|=s|1;}
            for(int i=2;i<n;i++)if(score+h[1][i]-c[i]+h[0][t.root[i]]==want){
                W=true;used|=s|(1<<slot(1,i))|(1<<slot(0,t.root[i]));
            }
        }
        if(!D||!W)return false;
        for(int m:p.masks){
            int s=minimum(f.upper[m],v);
            for(int i=0;i<n;i++)if(m>>i&1)for(int j=0;j<i;j++)if(m>>j&1)
                if(h[i][j]==s)contact[m]|=1<<slot(i,j);
        }
        for(auto& gr:groups){
            bool ok=false;
            for(int m:gr)ok|=bool(contact[m]&used);
            if(!ok)return false;
        }
        return true;
    }
};
bool prune(const Family& f,const Problem& p,th6::Chart& chart){
    Tests check(p.n,f,p);
    auto& table=chart.rays;
    int size=int(table.size());
    vector<int> angle,mark;
    for(int i=0;i<size;i++){
        auto& r=table[i];
        if(value(f.W,r.v))angle.push_back(i);
        if(r.v[0]||r.v[1])mark.push_back(i);
    }
    vector<char> ok(size);
    for(int i:angle)for(int j:mark){
        auto shared=table[i].f&table[j].f;
        if(!chart.compatible(shared))continue;
        Dir z{};
        for(int t=0;t<f.dim;t++)z[t]=table[i].v[t]+table[j].v[t];
        if(!check.possible(z))continue;
        ok[i]=ok[j]=true;
        for(int k=0;k<size;k++)if(!ok[k]&&chart.compatible(shared&table[k].f)){
            Dir h=z;
            for(int t=0;t<f.dim;t++)h[t]+=table[k].v[t];
            if(check.possible(h))ok[k]=true;
        }
    }
    int k=0;
    for(int i=0;i<size;i++)if(ok[i])table[k++]=table[i];
    table.resize(k);
    return k>0;
}
struct Stats {
    LL charts=0,active=0,steps=0,rays=0,peak=0,moving=0,nonneg=0;
    void report(ostream& out)const{
        out<<charts<<" "<<active<<" "<<steps<<" "<<rays<<" "<<peak<<" "<<moving<<" "<<nonneg;
    }
};
struct Scan {
    Problem& p;
    const Family& f;
    const th6::Chart& x;
    Stats& stats;
    int words,dimension,cols,next,xbits,ncols;
    vector<Ray> rays;
    int cap(int m,const Ray& y)const{return minimum(f.upper[m],y.x);}
    bool adjacent(int i,int j,Face& common)const{
        th6::Face a;
        int count=0;
        for(int k=0;k<words;k++){
            auto u=common.z[k]=rays[i].f.z[k]&rays[j].f.z[k];
            if(k<xbits)a.z[k]=u;
            count+=__builtin_popcountll(u);
        }
        if(count<dimension-2||!x.compatible(a))return false;
        for(auto& g:p.blocks){
            const int b=g.treebit/64;
            if(!common.z[b]&&(g.trees.size()<=64||!common.z[b+1]))return false;
        }
        for(int k=0;k<int(rays.size());k++)if(k!=i&&k!=j&&rays[k].f.includes(common,words))return false;
        return true;
    }
    void cut(const vector<int>& v){
        vector<int> pos,neg;
        vector<Ray> out;
        for(int i=0;i<int(rays.size());i++){
            if(v[i]>0)pos.push_back(i);
            if(v[i]<0)neg.push_back(i);
        }
        assert(!neg.empty());
        words=(next+63)/64;
        for(int i:neg)for(int j:pos){
            Ray y;
            if(!adjacent(i,j,y.f))continue;
            y.f.set(next);
            LL g=0,z[DIM];
            for(int k=0;k<cols;k++){
                z[k]=LL(v[j])*rays[i].x[k]-LL(v[i])*rays[j].x[k];
                g=gcd(g,z[k]);
            }
            assert(g);
            for(int k=0;k<cols;k++){
                assert(abs(z[k]/g)<1000000);
                y.x[k]=int(z[k]/g);
            }
            out.push_back(y);
        }
        for(int i=0;i<int(rays.size());i++)if(v[i]>=0){
            if(!v[i])rays[i].f.set(next);
            out.push_back(rays[i]);
        }
        rays.swap(out);next++;
        stats.steps++;
        stats.peak=max<LL>(stats.peak,rays.size());
    }
    Scan(Problem& problem,const Family& family,const th6::Chart& chart,Stats& tally):
        p(problem),f(family),x(chart),stats(tally){
        xbits=(x.nbits+63)/64;
        cols=f.dim;
        next=xbits*64;
        Face z;
        for(auto& g:p.blocks){
            assert(g.trees.size()<=128);
            g.start=cols;
            cols+=g.m+1;
            g.treebit=next;
            for(int i=0;i<int(g.trees.size());i++)z.set(next+i);
            next+=64*((g.trees.size()+63)/64);
        }
        assert(cols<=DIM);
        dimension=cols-f.dim+x.rank;
        for(auto& g:p.blocks){
            g.anchorbit=next++;
            z.set(g.anchorbit);
        }
        for(auto& v:x.rays){
            Ray r;r.f=z;
            for(int k=0;k<xbits;k++)r.f.z[k]=v.f.z[k];
            copy_n(v.v.begin(),f.dim,r.x.begin());
            for(auto& g:p.blocks){
                int c=cap(g.ff.front().second,r);
                fill_n(r.x.begin()+g.start,g.m,c);
                r.x[g.start+g.m]=g.l*c;
            }
            rays.push_back(r);
        }
        for(int i=0;i<xbits;i++)z.z[i]=~x.guards.z[i];
        for(auto& g:p.blocks){
            auto add=[&](int s,int u,int slack){
                Ray r;r.f=z;
                const int t=u-ones(g.ff.front().first&s)-slack;
                for(int j=0;j<g.m;j++)r.x[g.start+j]=t+((s>>j)&1);
                r.x[g.start+g.m]=g.l*t+u;
                for(int j=0;j<int(g.trees.size());j++)
                    if(ones(g.trees[j]&s)!=u)r.f.clear(g.treebit+j);
                if(slack)r.f.clear(g.anchorbit);
                rays.push_back(r);
            };
            for(auto [s,u]:g.initial())add(s,u,0);
            add(0,0,1);
        }
    }
    void solve(){
        for(auto& g:p.blocks){
            // Deal with one mask at a time. Its upper bound is linear on every allowed face.
            for(int i=1,j;i<int(g.ff.size());i=j){
                int mask=g.ff[i].second;
                vector<int> entries;
                for(j=i;j<int(g.ff.size())&&g.ff[j].second==mask;j++)
                    entries.push_back(g.ff[j].first);
                while(!entries.empty()){
                    int nr=int(rays.size());
                    vector<int> base(nr),trial(nr),side;
                    for(int k=0;k<nr;k++)base[k]=rays[k].x[g.start+g.m]+cap(mask,rays[k]);
                    LL best=LLONG_MAX;
                    int which=-1;
                    for(int t=0;t<int(entries.size());t++){
                        int pos=0,neg=0;
                        for(int k=0;k<nr;k++){
                            int y=trial[k]=base[k]-g.sum(rays[k],entries[t]);
                            neg+=(y<0);pos+=(y>0);
                        }
                        if(!neg){entries.erase(entries.begin()+t);t--;continue;}
                        LL cost=LL(pos+neg)*(nr+1)-neg;
                        if(cost<best){best=cost;side=trial;which=t;}
                    }
                    if(which<0)break;
                    entries.erase(entries.begin()+which);
                    cut(side);
                }
            }
        }
    }
    void emit(int id,int family){
        stats.rays+=rays.size();
        for(auto& r:rays){
            int w=value(f.W,r.x);
            if(!(r.x[0]+r.x[1])||!w)continue;
            stats.moving++;
            if(*min_element(r.x.begin()+f.dim,r.x.begin()+cols)<0)continue;
            stats.nonneg++;
            cout<<"R "<<id<<" "<<family<<" "<<r.x[0]<<" "<<r.x[1]<<" "<<w<<" "<<value(f.QF,r.x);
            for(int i=2;i<p.n;i++)cout<<" "<<value(f.c[i],r.x);
            for(int mask:p.bridges)cout<<" "<<cap(mask,r);
            for(auto& g:p.blocks)for(int j=0;j<g.m;j++)cout<<" "<<r.x[g.start+j];
            cout<<"\n";
        }
    }
};
Family five(){
    Family f(0);
    cin>>f.dim;
    auto linear=[&](){
        Linear s{};
        for(int i=0;i<f.dim;i++)cin>>s[i];
        return s;
    };
    f.W=linear();f.c[2]=linear();f.QF=linear();
    f.c[3]={};f.c[4]={};
    for(int i=0;i<32;i++){
        int n;cin>>n;
        f.upper[i].clear();
        while(n--)f.upper[i].push_back(linear());
    }
    return f;
}
void scan(int id,Problem& p,vector<Family>& families,Stats& s){
    for(int k=0;k<int(families.size());k++){
        auto& f=families[k];
        s.charts++;
        set<Caps> distinct;
        bool angle=false,mark=false;
        for(int m:p.masks){
            auto& cs=f.upper[m];
            for(auto& a:cs){
                mark|=(a[0]||a[1]);
                angle|=(value(a,f.W)>0);
            }
            if(cs.size()>1)distinct.insert(cs);
        }
        // An absent coordinate spans a direct summand, hence cannot occur together
        // with a nonzero coordinate in the other group on a lifted extreme ray.
        if(!angle||!mark)continue;
        f.families.assign(distinct.begin(),distinct.end());
        th6::Chart chart(f);
        if(!prune(f,p,chart))continue;
        s.active++;
        Scan run(p,f,chart,s);
        run.solve();
        run.emit(id,k);
    }
}
} // namespace small
int main(int argc,char** argv){
    ios::sync_with_stdio(false);cin.tie(nullptr);
    vector<Family> f5,f6;
    for(int i=0;i<5;i++)f5.push_back(small::five());
    for(int i=0;i<33;i++)f6.emplace_back(i);
    int id;
    const int lo=argc>=2?atoi(argv[1]):0,hi=argc>=3?atoi(argv[2]):INT_MAX;
    small::Stats total;
    while(cin>>id){
        small::Problem p;p.read();
        if(id<lo||id>=hi)continue;
        small::Stats s;
        small::scan(id,p,p.n==5?f5:f6,s);
        cout<<"S "<<id<<" ";s.report(cout);cout<<"\n";
        total.charts+=s.charts;total.active+=s.active;total.rays+=s.rays;
        total.peak=max(total.peak,s.peak);total.nonneg+=s.nonneg;
        if((id-lo+1)%500==0){
            cerr<<id<<" "<<total.charts<<" "<<total.active<<" "<<total.rays<<" "
                <<total.peak<<" "<<total.nonneg<<" "<<double(clock())/CLOCKS_PER_SEC<<endl;
        }
    }
}
