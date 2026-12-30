// Charge-independent obstruction to four disjoint quark loops on the moving supports.
// Roots 0,1 are the two current insertions. Edges retain their multiplicity.
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <map>
#include <utility>
#include <vector>
using namespace std;
using Row=vector<int>;
using Bucket=array<int,7>;
map<Bucket,long long> stats;
long long diagrams=0;
struct Side {
    Row bridge, ring;
    Side()=default;
    Side(istream &fin,int n){
        for(int j=0;j<n;++j){ int x;fin>>x;assert(fin && x>0);bridge.push_back(x);}
    }
};
struct Forward {
    int n,k,V=2,E=0,a[20],b[20],deg[14]{},point[2][8]{},u[14][3]{};
    Forward(int n_,int k_,const Side& left,const Side& right):n(n_),k(k_){
        build(0,left);build(1,right);
        for(int j=0;j<n;++j) add(point[0][j],point[1][j]);
        assert(V==2+2*k && E==3*k+2);
        for(int i=0;i<V;++i)assert(deg[i]==3-(i<2));
    }
    void add(int p,int q){
        assert(p!=q && p>=0 && q>=0 && p<V && q<V && E<20);
        a[E]=p;b[E]=q;++E;
        assert(deg[p]<3 && deg[q]<3);
        u[p][deg[p]++]=q;u[q][deg[q]++]=p;
    }
    void build(int s,const Side& t){
        int pos[256], mask=0, full=(1<<n)-1;
        pos[full]=s;
        for(int m:t.bridge){
            assert(m<full && __builtin_popcount(m)>=2);
            pos[m]=V++;
        }
        int start=V;
        for(int q:t.ring){assert(!(mask&q));mask|=q;++V;}
        assert(V<=14);
        auto parent=[&](int m){
            int qmin=full;
            for(int q:t.bridge)if(q!=m && (q&m)==m && q<qmin) qmin=q;
            if(qmin==mask && m!=mask){
                for(int j=0;j<int(t.ring.size());++j)
                    if((m&t.ring[j])==m)return start+j;
                assert(false);
            }
            return pos[qmin];
        };
        for(int m:t.bridge) add(pos[m],parent(m));
        if(mask){
            assert(mask==full || find(t.bridge.begin(),t.bridge.end(),mask)!=t.bridge.end());
            int h=pos[mask];
            for(int i=start;i<V;++i){add(h,i);h=i;}
            add(h,pos[mask]);
        }
        for(int j=0;j<n;++j)point[s][j]=parent(1<<j);
    }
    // Suppress the two bivalent vertices. A self-loop would have only
    // one strong vertex and cannot be an allowed quark trace.
    pair<int,int> small()const{
        unsigned near[14]{};
        int pairs=0,triangles=0;
        for(int i=2;i<V;++i)for(int j=0;j<3;++j){
            int p=i,q=u[i][j];
            for(int t=0;q<2;++t){
                assert(t<2);
                int dest=u[q][0]==p?u[q][1]:u[q][0];p=q;q=dest;
            }
            assert(q!=i); // no hidden cycle through only one strong vertex
            if(q<i)continue;
            if(near[i]>>q&1){++pairs;continue;}
            triangles+=__builtin_popcount(near[i]&near[q]);
            near[i]|=1u<<q;near[q]|=1u<<i;
        }
        return {pairs,triangles};
    }
    // Independent fallback. The chords of a spanning tree give all even subgraphs.
    pair<int,int> direct()const{
        int parent[14],cols[14]{},basis[7],rank=0;
        for(int i=0;i<V;++i)parent[i]=i;
        for(int i=0;i<E;++i){
            int x=parent[a[i]],y=parent[b[i]];
            int row=cols[a[i]]^cols[b[i]]^(1<<i);
            if(x==y){basis[rank++]=row;continue;}
            for(int p=0;p<V;++p)if(parent[p]==x){
                cols[p]^=row;parent[p]=y;
            }
        }
        assert(rank==k+1);
        int best[2]{},bits=0;
        for(int c=1;c<(1<<rank);++c){
            bits^=basis[__builtin_ctz(c)];
            int nn[14]{};
            for(int t=bits;t;t&=t-1){
                int e=__builtin_ctz(t);
                nn[a[e]]|=1<<b[e];nn[b[e]]|=1<<a[e];
            }
            if(!nn[0]||!nn[1])continue;
            int touched=0,loops=0,sigma=0;
            bool ok=true;
            for(int x=0;x<V && ok;++x)if(nn[x] && !(touched>>x&1)){
                int seen=0,todo=1<<x;
                while(todo){
                    int v=__builtin_ctz(todo);
                    seen|=1<<v;
                    todo=(todo|nn[v])&~seen;
                }
                touched|=seen;
                ++loops;
                if((seen&3)==1)sigma=1;
                int minvertices=((seen&3)==1 || (seen&3)==2)?3:2;
                if(__builtin_popcount(seen&~3)<minvertices)ok=false;
            }
            if(ok)best[sigma]=max(best[sigma],loops);
        }
        return {best[0],best[1]};
    }
    void count(int tag,int m) const{
        ++diagrams;
        auto [x,y]=small();
        // At least k-2 circles would need 4(k-2)-2x-y strong vertices.
        bool simple=4*(k-2)-2*x-y>2*k;
        int ns=0,sg=0;
        if(!simple){
            auto q=direct(); ns=q.first;sg=q.second;
        }
        Bucket h={n,tag,m,x,y,ns,sg};
        if(max(ns,sg)>=k-2 && !stats.count(h)){
            cout<<"E";
            for(int z:h)cout<<' '<<z;
            for(int i=0;i<E;++i)cout<<' '<<a[i]<<' '<<b[i];
            cout<<'\n';
        }
        stats[h]++;
    }
};

static Row ints(istream &in){
    int n;in>>n;assert(n>=0);
    Row r(n);for(auto&x:r)in>>x;assert(in);return r;
}
int main(){
    ios::sync_with_stdio(false);cin.tie(nullptr);
    int mode;cin>>mode;
    if(mode==5){
        int count;cin>>count;
        for(int a=0;a<count;++a){
            int p;cin>>p;
            Side l(cin,5),r(cin,5);
            Forward(7,5,l,r).count(p,8);
        }
    }else if(mode==7){
        int tag;
        while(cin>>tag){
            if(tag<0)break;
            int n,groups,hits;cin>>n>>groups>>hits;
            vector<Side>table(n);
            for(auto&t:table){
                int k;cin>>k;assert(k==1||k==3);
                t.bridge=ints(cin);
                if(k==3)t.ring=ints(cin);
            }
            vector<Row> family;
            for(int j=0;j<groups;++j)family.push_back(ints(cin));
            for(int h=0;h<hits;++h){
                int x,y,m;cin>>x>>y>>m;
                for(int i:family.at(x))for(int j:family.at(y)){
                    const auto&l=table.at(i);
                    const auto&r=table.at(j);
                    assert(l.ring.empty() && !r.ring.empty());
                    Forward(7,6,l,r).count(tag,m);
                }
            }
        }
        assert(tag<0);
    }else {
        assert(mode==8);
        int size;cin>>size;
        Row tags(size),slopes(size),expect(size);
        for(int i=0;i<size;++i)cin>>tags[i]>>slopes[i]>>expect[i];
        int lines=0;char kind;
        while(cin>>kind){
            if(kind=='S'){
                int n,t;long long actual;cin>>n>>t>>actual;
                assert(n==8 && t==size && actual==diagrams && lines==size);
                break;
            }
            int idx;cin>>idx;
            if(kind=='R'){
                int lo,hi;cin>>lo>>hi;
                assert(idx==lines++ && lo>=hi && hi==expect.at(idx));
            }else{
                assert(kind=='P' && idx==lines-1);
                Side l(cin,6),r(cin,6);
                Forward(8,6,l,r).count(tags.at(idx),slopes.at(idx));
                --expect.at(idx);
            }
        }
        assert(kind=='S');
        for(int x:expect)assert(x==0);
    }
    assert(cin);string term;assert(!(cin>>term));
    for(auto &[row,v]:stats){
        cout<<"H";for(int x:row)cout<<' '<<x;
        cout<<' '<<v<<'\n';
    }
    cout<<"S "<<diagrams<<'\n';
}
