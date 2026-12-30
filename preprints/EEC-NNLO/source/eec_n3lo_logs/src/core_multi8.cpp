// Project the single-loop blocks of the third-flavour eight-leg core.
// All columns are actual resistances; the auxiliary full mask is released.
#define TREE_GROUND_LIB
#include "grounded.cpp"
#include <functional>
#include <unordered_map>
#ifdef NDEBUG
#error "Run with assertions"
#endif
namespace cm8 {
using Small=unsigned char;
using Bits=unsigned;
int pop(Bits v){return __builtin_popcount(v);}
int low(Bits v){assert(v);return __builtin_ctz(v);}
int lo[P],hi[P];
Bits pairs[M]{};
int from[N][N];
struct Perm {
    array<int,N> slot;
    int mask[M]{};
};
vector<Perm> permutations;
void setup(){
    n=N;r=R;m=M-1;nv=K;
    for(int i=1;i<N;i++)for(int j=0;j<i;j++){
        int t=offset(i,j);
        lo[t]=j;hi[t]=i;
        from[i][j]=from[j][i]=t;
        for(int g=1;g<M;g++)if((g>>i)&(g>>j)&1)pairs[g]|=1u<<t;
    }
    Perm p{};iota(p.slot.begin(),p.slot.end(),0);
    do {
        for(int l=1;l<M;l++)p.mask[l]=p.mask[l&(l-1)]|(1<<p.slot[low(l)]);
        permutations.push_back(p);
    }while(next_permutation(p.slot.begin()+2,p.slot.end()));
    assert(permutations.size()==720);
}
struct Stats{
    Z assign[4]{},present=0,joins=0,connected=0,options=0,compatible=0,lab=0,screens=0,
      evaluated=0,vertices=0,hits=0,match=0;
    void write(ostream& s)const{
        for(auto u:assign)s<<" "<<u;
        for(auto c:{present,joins,connected,options,compatible,lab,screens,evaluated,vertices,hits,match})s<<" "<<c;
    }
};
struct Link{
    int i,j,g;
};
struct Cycle{
    int k;
    vector<Link> terms;
};
struct Graph{
    int id,twins;
    vector<int> bridges,possible;
    vector<Cycle> rings;
    void read(){
        int q,nr;
        cin>>id>>twins>>q;assert(q>0&&twins>=0&&twins<=3);
        bridges.resize(q);
        for(int& x:bridges)cin>>x;
        assert(bridges.back()==255);
        cin>>nr;rings.resize(nr);assert(nr==2||nr==3);
        set<int> all(bridges.begin(),bridges.end());
        for(auto& c:rings){
            cin>>c.k>>q;assert(c.k>=3&&c.k<=5);
            c.terms.resize(q);
            for(auto& [i,j,g]:c.terms){cin>>i>>j>>g;all.insert(g);}
        }
        possible.assign(all.begin(),all.end());
        assert(cin.good());
    }
};
struct UF{
    int par[P];
    UF(){iota(par,par+P,0);}
    int root(int j){return j==par[j]?j:par[j]=root(par[j]);}
    void link(int i,int j){par[root(i)]=root(j);}
};
struct Net{
    int dim=0;
    int col[P]{};
};
struct Profile{
    int e[N],z[N][N],theta[P],bound[M];
    Bits slots[M],heat=0;
    int total=0;
    vector<pair<Bits,int>> nodes;
    int descending[P];
    unordered_map<Bits,Net> memo;
    void read(){
        for(int& v:e)cin>>v;
        for(auto& row:z)for(int& v:row)cin>>v;
        assert(cin.good());
        w=z[0][1];marka=e[0];markb=e[1];
        for(int i=1;i<N;i++){
            total+=*max_element(z[i],z[i]+i);
            if(z[0][i]==-e[i])heat|=1u<<from[0][i];
        }
        S=2*accumulate(e+2,e+N,0)+total-w;
        assert(w>0&&marka+markb>0);
        iota(descending,descending+P,0);
        sort(descending,descending+P,[&](int x,int y){return z[lo[x]][hi[x]]>z[lo[y]][hi[y]];});
        map<int,Bits> level;
        for(int t=0;t<P;t++){
            int i=lo[t],j=hi[t];
            theta[t]=z[i][j]+e[i]+e[j];
            assert(theta[t]>=0&&theta[t]<=6);
            int cluster=1<<i;
            for(int q=0;q<N;q++)if(q!=i&&z[i][q]>=z[i][j])cluster|=1<<q;
            level[cluster]|=1u<<t;
        }
        for(auto [g,L]:level){
            UF u;int needed=0;
            for(Bits s=L;s;s&=s-1){
                int k=low(s),i=lo[k],j=hi[k];
                // Children joined by strictly higher slots.
                for(int h=0;h<N;h++)if((g>>h&1)&&h!=i&&z[h][i]>z[i][j])u.link(i,h);
                for(int h=0;h<N;h++)if((g>>h&1)&&h!=j&&z[h][j]>z[i][j])u.link(j,h);
            }
            for(int j=0;j<N;j++)if((g>>j&1)&&u.root(j)==j)needed++;
            assert(needed>=2);
            nodes.emplace_back(L,needed-1);
        }
        sort(nodes.begin(),nodes.end(),[](auto x,auto y){return pop(x.first)<pop(y.first);});
        for(int l=0;l<M;l++){
            bound[l]=100;slots[l]=0;
            for(Bits v=pairs[l];v;v&=v-1){
                int k=low(v),q=theta[k];
                if(q<bound[l]){bound[l]=q;slots[l]=0;}
                if(q==bound[l])slots[l]|=1u<<k;
            }
        }
    }
    bool twin(int i,int j) const {
        if(e[i]!=e[j])return false;
        for(int h=0;h<N;h++)if(h!=i&&h!=j&&z[i][h]!=z[j][h])return false;
        return true;
    }
    bool possible(Bits edges)const{
        for(auto [v,need]:nodes)if(pop((edges|heat)&v)<need)return false;
        return true;
    }
    Net network(Bits edges)const {
        Net net;
        UF points,eq;
        int weight=0,count=0;
        Bits path[N][N]{};
        for(int t:descending)if(edges>>t&1){
            int i=lo[t],j=hi[t],a=points.root(i),b=points.root(j);
            if(a==b){
                for(Bits s=path[i][j];s;s&=s-1){
                    int k=low(s);
                    if(z[i][j]==z[lo[k]][hi[k]])eq.link(k,t);
                }
            }else{
                for(int x=0;x<N;x++)if(points.root(x)==a)
                    for(int y=0;y<N;y++)if(points.root(y)==b)
                        path[x][y]=path[y][x]=path[x][i]|path[j][y]|(1u<<t);
                points.link(i,j);weight+=z[i][j];count++;
            }
        }
        if(count!=N-1||weight!=total)return net;
        for(Bits s=path[0][1];s;s&=s-1){
            int k=low(s);
            if(z[lo[k]][hi[k]]==w)eq.link(0,k);
        }
        int cls[P]{};
        net.dim=N;
        for(Bits s=edges|1;s;s&=s-1){
            int k=low(s),p=eq.root(k);
            if(!cls[p])cls[p]=net.dim++;
            net.col[k]=cls[p];
        }
        assert(net.dim<=2*N-1);
        return net;
    }
    const Net& get(Bits edges){
        auto [it,newone]=memo.try_emplace(edges|heat);
        if(newone)it->second=network(edges|heat);
        return it->second;
    }
};
using Limit=array<Small,11>;
using Order=array<int,6>;
struct Chamber{
    int size,first=0,top=0,lim[5][5]{};
    Order v{};
    vector<Order> out;
    bool locked()const{
        Rank mat;
        for(int i=0;i<size;i++){
            if(i!=first&&v[i]==top){
                Row q{};q[i]++;q[first]--;
                mat.add(q,size);
            }
            for(int j=0;j<i;j++)if(v[i]+v[j]==top+lim[i][j]){
                Row q{};q[i]++;q[j]++;q[first]--;
                mat.add(q,size);
            }
        }
        return mat.rank==size;
    }
    void assign(int i){
        if(i==size){if(locked())out.push_back(v);return;}
        assert(i>=0&&i<5);
        if(i==first){assign(i+1);return;}
        int bound=min(top-int(i<first),lim[i][first]);
        for(int j=0;j<i;j++)bound=min(bound,lim[i][j]+top-v[j]);
        for(int x=0;x<=bound;x++){
            bool ok=(x==top);
            for(int j=0;j<size&&!ok;j++)if(i!=j){
                int want=lim[i][j]+top-x;
                if(j<i||j==first)ok=v[j]==want;
                else ok=0<=want&&want<=top;
            }
            if(ok){v[i]=x;assign(i+1);}
        }
    }
    vector<Order> solve(const Limit& l){
        size=l[0];int hi=0;
        for(int j=1;j<size;j++)for(int i=0;i<j;i++){
            lim[i][j]=lim[j][i]=l[1+from[i][j]];
            if(lim[i][j]<100)hi=max(hi,lim[i][j]);
        }
        for(top=0;top<=2*hi;top++)for(first=0;first<size;first++){
            v[first]=v[5]=top;
            assign(0);
        }
        return move(out);
    }
};
map<Limit,vector<Order>> catalog;
struct Pick{
    const Order* d;
    Bits all;
};
struct Search{
    const Graph& graph;
    const Perm& perm;
    Profile& prof;
    Stats& counts;
    int id,profile;
    ostream& data;
    vector<Pick> pool[3];
    const Order* current[3]{};
    int cap(int l) const {return prof.bound[perm.mask[l]];}
    Bits active(int l)const{return prof.slots[perm.mask[l]];}
    void solve(){
        counts.joins++;
        Bits full=0,bridge=0;
        for(int g:graph.possible)full|=active(g);
        if(!prof.possible(full)||!prof.get(full).dim)return;
        counts.connected++;
        for(int g:graph.bridges)bridge|=active(g);
        int r=0;
        for(auto& loop:graph.rings){
            Limit k;
            k.fill(100);k[0]=loop.k;
            for(auto [i,j,l]:loop.terms)k[1+from[i][j]]=cap(l);
            auto [it,created]=catalog.try_emplace(k);
            if(created)it->second=Chamber{}.solve(k);
            if(it->second.empty())return;
            for(auto& t:it->second){
                Bits mask=0;
                for(auto [i,j,l]:loop.terms)if(t[i]+t[j]-t[5]==cap(l))mask|=active(l);
                pool[r].push_back({&t,mask});
            }
            r++;
        }
        combine(0,bridge);
    }
    void combine(int i,Bits mask){
        if(i==int(graph.rings.size())){
            counts.options++;
            const auto& net=prof.get(mask);
            if(!net.dim)return;
            counts.compatible++;
            inspect(net);
            return;
        }
        for(auto& x:pool[i]){
            current[i]=x.d;combine(i+1,mask|x.all);
        }
    }
    void inspect(const Net& net);
    bool real_rank(const Net& net)const;
    bool share_rank(const Range& f)const;
    int start(int col)const{
        for(auto& loop:graph.rings)col+=loop.k;
        return col;
    }
};

bool Search::real_rank(const Net& net)const{
    int dim=start(net.dim);
    assert(dim<=K);
    Rank mat;
    for(int i=0;i<N;i++)if(!prof.e[i]){
        Row q{};q[i]=1;mat.add(q,dim);
    }
    for(Bits v=prof.heat;v;v&=v-1){
        int t=low(v);
        Row q{};q[hi[t]]=1;q[net.col[t]]++;
        mat.add(q,dim);
    }
    auto theta=[&](Row& q,int pos,int sign){
        assert(net.col[pos]>=N&&net.col[pos]<net.dim);
        q[lo[pos]]+=sign;q[hi[pos]]+=sign;q[net.col[pos]]+=sign;
    };
    // The derivative of a bridge is common to every one of its minimizing slots.
    for(int g:graph.bridges){
        auto v=active(g);
        for(Bits y=v&(v-1);y;y&=y-1){
            Row q{};theta(q,low(v),1);theta(q,low(y),-1);mat.add(q,dim);
        }
    }
    int base=net.dim,idx=0;
    for(auto& c:graph.rings){
        auto& d=*current[idx++];
        int pivot=int(find(d.begin(),d.begin()+c.k,d[5])-d.begin());
        assert(pivot<c.k);
        for(int i=pivot+1;i<c.k;i++)if(d[i]==d[5]){
            Row q{};q[base+pivot]=1;q[base+i]=-1;mat.add(q,dim);
        }
        for(auto [i,j,l]:c.terms)if(d[i]+d[j]-d[5]==cap(l)){
            for(Bits y=active(l);y;y&=y-1){
                Row q{};theta(q,low(y),-1);
                q[base+i]++;q[base+j]++;q[base+pivot]--;
                mat.add(q,dim);
            }
        }
        base+=c.k;
    }
    assert(mat.rank<dim);
    return mat.rank==dim-1;
}

bool Search::share_rank(const Range& f)const{
    int dim=start(r+int(graph.bridges.size()));
    assert(dim<=K);
    Rank mat;
    Row rep[P]{};
    Bits seen=0;
    auto add=[&](int l,int value,const Row& q){
        bool ok=false;
        for(Bits y=pairs[perm.mask[l]]&f.used;y;y&=y-1){
            int p=low(y);
            if(hh[lo[p]][hi[p]]!=value)continue;
            ok=true;
            if(!(seen>>p&1)){
                seen|=1u<<p;
                rep[p]=q;
            }else{
                Row eq=q;
                for(int i=r;i<dim;i++)eq[i]-=rep[p][i];
                mat.add(eq,dim);
            }
        }
        return ok;
    };
    int pos=r;
    for(int l:graph.bridges){
        Row q{};q[pos++]=1;
        if(!add(l,cap(l),q))return false;
    }
    int idx=0;
    for(auto& c:graph.rings){
        auto& d=*current[idx++];
        int p=int(find(d.begin(),d.begin()+c.k,d[5])-d.begin());
        assert(p<c.k);
        for(int i=p+1;i<c.k;i++)if(d[i]==d[5]){
            Row q{};q[pos+p]=1;q[pos+i]=-1;mat.add(q,dim);
        }
        for(auto [i,j,l]:c.terms){
            Row q{};q[pos+i]++;q[pos+j]++;q[pos+p]--;
            add(l,d[i]+d[j]-d[5],q);
        }
        pos+=c.k;
    }
    assert(pos==dim&&seen==unsigned(f.used));
    for(int k=0;k<K;k++)if(f.basis.rows[k][k]){
        const Row& q=f.basis.rows[k];
        Row eq{};
        copy(q.begin(),q.begin()+r,eq.begin());
        for(int i=0;i<P;i++)if(q[r+i]){
            assert(seen>>i&1);
            for(int j=r;j<dim;j++){
                Z z=Z(eq[j])+Z(q[r+i])*rep[i][j];
                assert(abs(z)<100000000);eq[j]=int(z);
            }
        }
        mat.add(eq,dim);
    }
    assert(mat.rank<dim);
    return mat.rank==dim-1;
}

void Search::inspect(const Net& net){
    if(!real_rank(net))return;
    counts.lab++;
    data<<"L "<<profile<<" "<<graph.id<<" "<<id;
    int line=0;
    for(auto& c:graph.rings){
        auto& d=*current[line++];
        for(int t=0;t<c.k;t++)data<<" "<<d[t];
    }
    data<<"\n";
    for(auto& row:hh)fill(row,row+N,0);
    auto paint=[&](int l,int H){
        for(Bits y=pairs[perm.mask[l]];y;y&=y-1){
            int t=low(y),i=lo[t],j=hi[t];
            assert(H<=prof.theta[t]);
            if(H>hh[i][j])hh[i][j]=hh[j][i]=H;
        }
    };
    for(int l:graph.bridges)paint(l,cap(l));
    int k=0;
    for(auto& c:graph.rings){
        auto& d=*current[k++];
        for(auto [i,j,l]:c.terms)paint(l,d[i]+d[j]-d[5]);
    }
    int q=0;
    for(int j=0;j<R;j++){
        lb[j]=max({0,hh[0][j+2]-marka,hh[1][j+2]-markb});
        q+=lb[j]==0;
    }
    if(q<2||accumulate(lb,lb+R,0)>S)return;
    counts.screens++;
    set<Point> good;
    for(int i=0;i<r;i++)if(!lb[i])for(int j=0;j<i;j++)if(!lb[j]){
        Poly poly(i,j);
        for(int k=0;k<int(poly.vs.size());){
            auto p=poly.lift(poly.vs[k]);
            if(good.count(p)){k++;continue;}
            counts.evaluated++;
            Range f(p);V plane{};
            if(f.cut(poly,plane)){
                assert(eval(poly.vs[k],plane)>0);
                poly.clip(plane);
            }else{good.insert(p);k++;}
        }
    }
    for(auto& p:good){
        counts.vertices++;
        Range f(p);
        if(!f.active())continue;
        counts.hits++;
        bool ok=share_rank(f);
        counts.match+=ok;
        data<<(ok?"X ":"F ")<<profile<<" "<<graph.id<<" "<<id;
        for(int l:graph.bridges)data<<" "<<cap(l);
        k=0;
        for(auto& c:graph.rings){
            auto& d=*current[k++];
            for(int i=0;i<c.k;i++)data<<" "<<d[i];
        }
        for(int j=0;j<R;j++)data<<" "<<p[perm.slot[j+2]-2];
        data<<" "<<p[R]<<"\n";
    }
}

void run(Profile& p,int index,const vector<Graph> rows[],ostream& dest){
    Stats stats;
    if(p.bound[255]==0){
        stats.present=1;
        set<array<int,N+P>> visited;
        for(int j=0;j<int(permutations.size());j++){
            auto& v=permutations[j];
            array<int,N+P> key;
            for(int i=0;i<N;i++)key[i]=p.e[v.slot[i]];
            for(int t=0;t<P;t++)key[N+t]=p.z[v.slot[lo[t]]][v.slot[hi[t]]];
            if(!visited.insert(key).second)continue;
            int twins=0;
            while(twins<3&&p.twin(v.slot[2+2*twins],v.slot[3+2*twins]))twins++;
            stats.assign[twins]++;
            for(int b=0;b<=twins;b++)for(auto& g:rows[b]){
                Search query{g,v,p,stats,j,index,dest};
                query.solve();
            }
        }
    }
    dest<<"S "<<index;
    stats.write(dest);
    dest<<"\n";
}
} // namespace cm8
int main(int argc,char**argv){
    ios::sync_with_stdio(false);cin.tie(nullptr);
    using namespace cm8;
    cm8::setup();
    assert(argc==5);
    vector<Graph> groups[4];
    int q;
    cin>>q;
    for(int i=0;i<q;i++){
        Graph g;g.read();assert(g.id==i);
        groups[g.twins].push_back(move(g));
    }
    int np;cin>>np;
    ofstream dest(argv[1]);
    int start=atoi(argv[2]),end=atoi(argv[3]),stride=atoi(argv[4]);
    for(int i=0;i<np;i++){
        Profile data;data.read();
        if(i<start||i>=end||(i-start)%stride)continue;
        run(data,i,groups,dest);
        if((i-start)%(stride*100)==0)cerr<<"p "<<i<<" keys "<<catalog.size()<<" sec "<<double(clock())/CLOCKS_PER_SEC<<endl;
    }
    dest.close();assert(dest.good());
}
