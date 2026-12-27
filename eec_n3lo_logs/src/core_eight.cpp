// Direct lab contacts and physical length columns for the N=8 one-loop cuts.
#define TREE_GROUND_LIB
#include "grounded.cpp"
#include <unordered_map>
#ifdef NDEBUG
#error "The geometric and integer checks require assertions"
#endif

namespace core8 {
struct Key {
    int k, L, H; // cycle length, number of bridges, number of cut bubbles
    int bridges[11], sector[10], bubble[3];
};
struct Pair {int i,j;};
Pair link[P];
int subpairs[M], ii[10], jj[10];
using Seq = array<int,N>;
using Order = array<int,5>;
struct Label {
    Seq E, z[N];
    int theta[P], cap[M], mini[M], thermal, w0, S0;
    vector<int> gates;
    bool read(){
        for(int& x:E)cin>>x;
        for(auto& row:z)for(int& x:row)cin>>x;
        assert(cin.good());
        w0=z[0][1];S0=2*accumulate(E.begin()+2,E.end(),0)-w0;
        assert(w0>0&&E[0]+E[1]>0);
        for(int i=1;i<N;i++)S0+=*max_element(z[i].begin(),z[i].begin()+i);
        thermal=0;
        for(int t=0;t<P;t++){
            auto [i,j]=link[t];
            theta[t]=E[i]+E[j]+z[i][j];
            assert(theta[t]>=0);
            if(!i&&z[i][j]==-E[j])thermal|=1<<t;
        }
        for(int u=0;u<M;u++){
            cap[u]=100;mini[u]=0;
            for(int g=subpairs[u];g;g&=g-1){
                int t=__builtin_ctz(g);
                if(theta[t]<cap[u]){cap[u]=theta[t];mini[u]=0;}
                if(theta[t]==cap[u])mini[u]|=1<<t;
            }
        }
        if(cap[255])return false;
        // For every cut at least one highest crossing edge must be present.
        gates.clear();
        for(int u=1;u<128;u++){
            int hi=-100,mask=0;
            for(int t=0;t<P;t++){
                auto [i,j]=link[t];
                if(!((u>>i^u>>j)&1))continue;
                if(z[i][j]>hi){hi=z[i][j];mask=0;}
                if(z[i][j]==hi)mask|=1<<t;
            }
            if(mask&(thermal|mini[255]))continue;
            bool skip=false;
            for(auto v:gates)if((mask&v)==v){skip=true;break;}
            if(!skip){
                gates.erase(remove_if(gates.begin(),gates.end(),[&](int v){
                    return (mask&v)==mask;
                }),gates.end());
                gates.push_back(mask);
            }
        }
        sort(gates.begin(),gates.end(),[](int i,int j){
            return __builtin_popcount(i)<__builtin_popcount(j);
        });
        return true;
    }
    bool connects(int active)const{
        for(int g:gates)if(!(active&g))return false;
        return true;
    }
} lab;
struct Contact {
    int t, height;
    Row q;
};
inline void diff(Rank& mat,Row a,const Row& b,int dim){
    for(int j=0;j<dim;j++)a[j]-=b[j];
    mat.add(a,dim);
}
// Ranks in the actual maximum-tree face. A single representative is
// retained for each pair after equating parallel leading contributions.
bool exchange(Rank& mat,int active,Row form[P],int dim,bool fixed){
    Contact edges[P+N];
    int len=0;
    for(int i=0;i<N;i++)if(!lab.E[i]){
        Row q{};q[i]=1;mat.add(q,dim);
    }
    for(int g=active;g;g&=g-1){
        int t=__builtin_ctz(g);auto [i,j]=link[t];
        Row q=fixed?Row{}:form[t];
        q[i]--;q[j]--;edges[len++]={t,lab.z[i][j],q};
    }
    for(int g=lab.thermal;g;g&=g-1){
        int t=__builtin_ctz(g);auto [i,j]=link[t];assert(!i);
        Row q{};q[j]--;edges[len++]={t,lab.z[i][j],q};
    }
    Row virtual_edge{};virtual_edge[dim-1]=1;
    edges[len++]={0,lab.w0,virtual_edge};
    sort(edges,edges+len,[](auto& a,auto& b){return a.height>b.height;});
    int comp[N],path[N][N]{},tree[N],nedge=0;
    iota(comp,comp+N,0);
    int goal=dim-int(!fixed);
    for(int t=0;t<len;t++){
        auto [i,j]=link[edges[t].t];
        int a=comp[i],b=comp[j];
        if(a==b){
            for(int y=path[i][j];y;y&=y-1){
                auto& prev=edges[tree[__builtin_ctz(y)]];
                if(prev.height==edges[t].height)diff(mat,prev.q,edges[t].q,dim);
                if(mat.rank==goal)return true;
            }
            continue;
        }
        for(int u=0;u<N;u++)if(comp[u]==a)
            for(int v=0;v<N;v++)if(comp[v]==b)
                path[u][v]=path[v][u]=path[u][i]|path[j][v]|(1<<nedge);
        for(int u=0;u<N;u++)if(comp[u]==a)comp[u]=b;
        tree[nedge++]=t;
    }
    assert(nedge==N-1&&mat.rank<=goal);
    return mat.rank==goal;
}
Z audit[4][5]{}; // neither, just anchor, just second mark, both
vector<int> allowed;
void test_bubbles(){
    allowed.clear();
    for(auto [i,j]:link){
        int b=(1<<i)|(1<<j),group=b&3;
        int active=0;
        for(int u=1;u<M;u++)if(!(u&b)||(u&b)==b)active|=lab.mini[u];
        // This test uses only equality of the two attachment vertices.
        // E and lambda have not been compared against their transposes.
        audit[group][0]++;
        if(!lab.connects(active))continue;
        audit[group][1]++;
        Rank mat;
        if(!exchange(mat,active,nullptr,N+1,true))continue;
        audit[group][2]++;
        bool twin=lab.E[i]==lab.E[j];
        for(int v=0;v<N;v++)if(v!=i&&v!=j&&lab.z[i][v]!=lab.z[j][v])twin=false;
        if(!twin){
            audit[group][3]++;
            assert(group==1||group==2);
            int soft=(group==1?0:1), other=1-soft;
            int hard=i+j-soft;
            assert(lab.E[soft]>lab.E[hard]&&lab.z[soft][hard]==lab.w0
                   &&lab.z[other][hard]==lab.w0);
        }
        if(!twin&&lab.E[i]&&lab.E[j])audit[group][4]++;
        allowed.push_back(b);
    }
}
using Caps=array<int,11>;
map<Caps,vector<Order>> book;
struct Chamber {
    int k,top,first,bound[5][5]{};
    Order d{};
    vector<Order> good;
    void search(int i){
        if(i==k){
            Rank mat;
            for(int y=0;y<k;y++){
                if(y!=first&&d[y]==top){
                    Row q{};q[y]++;q[first]--;mat.add(q,k);
                }
                for(int x=0;x<y;x++)if(d[y]+d[x]-top==bound[x][y]){
                    Row q{};q[y]++;q[x]++;q[first]--;mat.add(q,k);
                }
            }
            if(mat.rank==k)good.push_back(d);
            return;
        }
        if(i<0||i>=5)abort();
        if(i==first){search(i+1);return;}
        int hi=min(top-int(i<first),bound[i][first]);
        for(int j=0;j<i;j++)hi=min(hi,bound[i][j]+top-d[j]);
        for(int a=0;a<=hi;a++){d[i]=a;search(i+1);}
    }
    vector<Order> solve(const Caps& c){
        k=c[10];int high=0;
        for(int x=0;x<k*(k-1)/2;x++){
            int v=c[x];if(v<100)high=max(high,v);
            bound[ii[x]][jj[x]]=bound[jj[x]][ii[x]]=v;
        }
        assert(high<40);
        for(top=0;top<=2*high;top++)for(first=0;first<k;first++){
            d[first]=top;search(0);
        }
        return move(good);
    }
};
struct Entry {
    int mask,h,a,b;  // if b is -1 this is a bridge
};
struct Candidate {
    int nb,k,p,count,high;
    Entry terms[21];
    Row form(const Entry& u,int begin)const{
        Row row{};row[begin+u.a]++;
        if(u.b>=0){row[begin+u.b]++;row[begin+p]--;}
        return row;
    }
    bool check(int active,const Order& d,const Range* range=nullptr)const{
        int begin=range?R:N;
        int dim=begin+nb+k+int(!range);
        Rank mat;
        for(int j=0;j<k;j++)if(nb+j!=p&&d[j]==high){
            Row q{};q[begin+nb+j]++;q[begin+p]--;mat.add(q,dim);
        }
        Row rep[P];
        int seen=0;
        for(int t=0;t<count;t++){
            auto& u=terms[t];
            int list=range?(subpairs[u.mask]&active):(u.h==lab.cap[u.mask]?lab.mini[u.mask]:0);
            auto q=form(u,begin);
            bool on=false;
            for(;list;list&=list-1){
                int z=__builtin_ctz(list);
                auto [i,j]=link[z];
                if(range&&hh[i][j]!=u.h)continue;
                on=true;
                if(seen>>z&1)diff(mat,q,rep[z],dim);
                else {rep[z]=q;seen|=1<<z;}
            }
            if(!on&&t<nb)return false;
        }
        assert(seen==active);
        if(!range)return exchange(mat,active,rep,dim,false);
        for(int v=0;v<K;v++)if(range->basis.rows[v][v]){
            const auto& e=range->basis.rows[v];
            Row q{};
            for(int i=0;i<R;i++)q[i]=e[i];
            for(int t=0;t<P;t++)if(e[R+t]){
                assert(active>>t&1);
                for(int j=R;j<dim;j++){
                    Z value=Z(q[j])+Z(e[R+t])*rep[t][j];
                    assert(abs(value)<100000000);q[j]=int(value);
                }
            }
            mat.add(q,dim);
        }
        assert(mat.rank<dim);
        return mat.rank==dim-1;
    }
};
Z stages[9]{};
unordered_map<int,bool> rigid;
int profile,shape_id;
bool direct;
bool printed[2]{};
Seq order;
void fibre(const Candidate& a0,const Order& d){
    set<Point> good;
    for(int i=0;i<r;i++)if(!lb[i])for(int j=0;j<i;j++)if(!lb[j]){
        Poly poly(i,j);
        for(int k=0;k<(int)poly.vs.size();){
            auto p=poly.lift(poly.vs[k]);
            if(good.count(p)){k++;continue;}
            Range a(p);V plane{};
            if(a.cut(poly,plane))poly.clip(plane);
            else{good.insert(p);k++;}
        }
    }
    stages[5]+=good.size();
    for(const auto& p:good){
        Range a(p);
        if(!a.active())continue;
        stages[6]++;
        if(!a0.check(a.used,d,&a))continue;
        stages[7]++;
        cout<<"X "<<shape_id<<' '<<profile;
        for(int i:order)cout<<' '<<i;
        for(int i=0;i<a0.nb;i++)cout<<' '<<a0.terms[i].h;
        for(int i=0;i<a0.k;i++)cout<<' '<<d[i];
        for(int i:p)cout<<' '<<i;
        cout<<'\n';
    }
}
struct Placement{
    Key key;
    void test(const int* rel){
        stages[0]++;
        int active=lab.mini[255],cover=0;
        for(int i=0;i<key.L;i++)active|=lab.mini[rel[key.bridges[i]]];
        int k=key.k,size=k*(k-1)/2;
        for(int i=0;i<size;i++)cover|=lab.mini[rel[key.sector[i]]];
        if(!lab.connects(active|cover))return;
        stages[1]++;
        Candidate a0;
        a0.k=k;a0.nb=key.L+1;
        for(int i=0;i<a0.nb;i++){
            int u=i==key.L?255:rel[key.bridges[i]];
            a0.terms[i]={u,lab.cap[u],i,-1};
        }
        Caps c{};c[10]=k;
        int ring[10];
        for(int t=0;t<size;t++){
            ring[t]=rel[key.sector[t]];
            c[t]=lab.cap[ring[t]];
        }
        auto [it,newkey]=book.try_emplace(c);
        if(newkey)it->second=Chamber{}.solve(c);
        for(const auto& d:it->second){
            int hits=active;
            int first=int(max_element(d.begin(),d.begin()+k)-d.begin());
            a0.high=d[first];a0.p=a0.nb+first;
            a0.count=a0.nb;
            for(int t=0;t<size;t++)if(ring[t]){
                int q=d[ii[t]]+d[jj[t]]-a0.high;
                assert(q<=c[t]);
                if(q==c[t])hits|=lab.mini[ring[t]];
                a0.terms[a0.count++]={ring[t],q,a0.nb+ii[t],a0.nb+jj[t]};
            }
            if(!lab.connects(hits))continue;
            stages[2]++;
            auto [test,init]=rigid.try_emplace(hits);
            if(init){
                Rank mat;
                test->second=exchange(mat,hits,nullptr,N+1,true);
            }
            if(!test->second&&!direct)continue;
            if(test->second)stages[8]++;
            if(!a0.check(hits,d))continue;
            assert(test->second);
            stages[3]++;
            for(int g=0;g<key.H;g++){
                int x=order[2*g],y=order[2*g+1];
                if(lab.E[x]==lab.E[y])continue;
                assert(x<2&&y>=2&&lab.E[x]>lab.E[y]);
                if(printed[x])continue;
                printed[x]=true;
                cout<<"W "<<x<<' '<<shape_id<<' '<<profile;
                for(int j:order)cout<<' '<<j;
                for(int j=0;j<a0.nb;j++)cout<<' '<<a0.terms[j].h;
                for(int j=0;j<a0.k;j++)cout<<' '<<d[j];
                cout<<'\n';
            }
            for(auto [i,j]:link)hh[i][j]=hh[j][i]=0;
            for(int i=0;i<a0.count;i++){
                auto& term=a0.terms[i];
                if(term.h<=0)continue;
                for(int g=subpairs[term.mask];g;g&=g-1){
                    auto [x,y]=link[__builtin_ctz(g)];
                    hh[x][y]=hh[y][x]=max(hh[x][y],term.h);
                }
            }
            int zeros=0,sum=0;
            for(int i=0;i<R;i++){
                lb[i]=max({0,hh[0][i+2]-marka,hh[1][i+2]-markb});
                sum+=lb[i];zeros+=!lb[i];
            }
            if(zeros<2||sum>S)continue;
            stages[4]++;
            fibre(a0,d);
        }
    }
};
struct Perm {
    Seq seq;
    int rel[M];
    int twins[3];
};
vector<Perm> perms;
vector<Placement> keys;
vector<int> shapes[4];
void preprocess(){
    for(int j=1;j<N;j++)for(int i=0;i<j;i++){
        int t=offset(i,j);link[t]={i,j};
        if(j<5){ii[t]=i;jj[t]=j;}
        for(int l=0;l<M;l++)if((l>>i&1)&&(l>>j&1))subpairs[l]|=1<<t;
    }
    Seq p;iota(p.begin(),p.end(),0);
    perms.reserve(40320);
    do{
        if(p[0]>p[1])continue;
        auto& perm=perms.emplace_back();
        perm.seq=p;perm.rel[0]=0;
        for(int t=1;t<M;t++)
            perm.rel[t]=perm.rel[t&(t-1)]|(1<<p[__builtin_ctz(t)]);
        for(int j=0;j<3;j++)perm.twins[j]=perm.rel[3<<(2*j)];
    }while(next_permutation(p.begin(),p.end()));
}
void read_keys(){
    int nt;cin>>nt;
    keys.resize(nt);
    for(int i=0;i<nt;i++){
        auto& a=keys[i].key;
        cin>>a.k>>a.L>>a.H;
        assert(a.k>=3&&a.k<=5&&a.L<=10&&a.H>=1&&a.H<=3);
        for(int t=0;t<a.L;t++)cin>>a.bridges[t];
        for(int t=0;t<a.k*(a.k-1)/2;t++)cin>>a.sector[t];
        for(int t=0;t<a.H;t++){
            cin>>a.bubble[t];assert(a.bubble[t]==(3<<(2*t)));
        }
        shapes[a.H].push_back(i);
    }
    assert(cin.good());
}
void run(){
    n=N;r=R;m=M-1;nv=K;
    preprocess();
    read_keys();
    int np;cin>>n>>np;assert(n==N);
    Z surviving=0;
    for(profile=0;profile<np;profile++){
        if(!lab.read())continue;
        surviving++;
        test_bubbles();
        rigid.clear();
        bool ok[M]{};for(int x:allowed)ok[x]=true;
        marka=lab.E[0];markb=lab.E[1];w=lab.w0;S=lab.S0;
        if(allowed.empty())continue;
        for(auto& p:perms){
            if(!ok[p.twins[0]])continue;
            order=p.seq;
            for(int j=1;j<=3;j++){
                if(!ok[p.twins[j-1]]||order[2*j-2]>order[2*j-1])break;
                for(int index:shapes[j]){
                    shape_id=index;
                    keys[index].test(p.rel);
                }
            }
        }
    }
    for(int i=0;i<4;i++){
        cout<<"A "<<i;for(Z x:audit[i])cout<<' '<<x;cout<<'\n';
    }
    cout<<"S "<<surviving;
    for(Z x:stages)cout<<' '<<x;
    cout<<'\n';
}
} // namespace core8
int main(int argc,char** argv){
    assert(argc==1||(argc==2&&string(argv[1])=="--direct"));
    core8::direct=argc==2;
    ios::sync_with_stdio(false);cin.tie(nullptr);
    core8::run();
}
