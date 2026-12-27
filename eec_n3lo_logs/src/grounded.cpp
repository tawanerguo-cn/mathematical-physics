// Grounded tree separator for the share (f) representation, 5 <= n <= 8.
// The vertices of each slice are found by successive *valid* halfspace
// cuts. Exact rank is tested before accepting a slice vertex as a ray.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <fstream>
#include <vector>
#include <set>
#include <map>
#include <numeric>
#include <string>
#include <sstream>
#include <tuple>
#include <ctime>
using namespace std;
using Z=long long;
constexpr int N=8, R=N-2, P=N*(N-1)/2, M=1<<N;
constexpr int K=R+P, B=R-2, A=R+1;
int n,r,m,nv,marka,markb,w,S;
int hh[N][N],lb[R];
int offset(int i,int j){if(i<j)swap(i,j);return i*(i-1)/2+j;}
int at(int i,int j){assert(i!=j);return r+offset(i,j);}
using Masks=vector<int>;
struct Lab{
    int h[M]{},w,a,b,S;
    Lab(){
        int e[N],z[N][N];
        for(int i=0;i<n;i++)cin>>e[i];
        for(int i=0;i<n;i++)for(int j=0;j<n;j++)cin>>z[i][j];
        assert(cin.good());
        w=z[0][1];a=e[0];b=e[1];
        S=2*accumulate(e+2,e+n,0)-w;
        for(int i=1;i<n;i++)S+=*max_element(z[i],z[i]+i);
        for(int l=1;l<=m;l++){
            h[l]=1000;
            for(int i=0;i<n;i++)if(l>>i&1)for(int j=0;j<i;j++)if(l>>j&1)
                h[l]=min(h[l],e[i]+e[j]+z[i][j]);
        }
    }
};
vector<Lab> prof;
void init(){
    int np;
    cin>>n>>np;
    assert(cin.good()&&n>=5&&n<=8);
    r=n-2;m=(1<<n)-1;nv=r+n*(n-1)/2;
    for(int i=0;i<np;i++)prof.emplace_back();
}
bool screen(const Lab &lab,const Masks& v){
    marka=lab.a;markb=lab.b;w=lab.w;S=lab.S;
    assert(lab.h[m]==0 && v.back()==m && w>0 && marka+markb>0);
    for(int i=0;i<n;i++)for(int j=0;j<n;j++)hh[i][j]=0;
    for(int l:v){
        int d=lab.h[l];
        assert(0<=d&&d<=100);
        for(int i=0;i<n;i++)if(l>>i&1)for(int j=0;j<i;j++)if(l>>j&1)
            hh[i][j]=hh[j][i]=max(hh[i][j],d);
    }
    assert(hh[1][0]<=marka+markb+w);
    int zeros=0,sum=0;
    for(int i=0;i<r;i++){
        int v=lb[i]=max({0,hh[0][i+2]-marka,hh[1][i+2]-markb});
        sum+=v;zeros+=(!v);
    }
    return zeros>=2&&sum<=S;
}
using Point=array<int,R+1>;
using V=array<int,B+1>;
using Row=array<int,K>;
struct Rank{
    int rank=0;
    Row rows[K]{};
    void add(Row v,int d){
        assert(d<=K);
        for(int i=0;i<d;i++)if(v[i]){
            if(!rows[i][i]){rows[i]=v;rank++;return;}
            int a=v[i],b=rows[i][i];
            int g=gcd(a,b);
            a/=g;b/=g;v[i]=0;
            Z t[K],q=0;
            for(int j=i+1;j<d;j++){
                assert(abs(v[j])<=100000000&&abs(rows[i][j])<=100000000);
                t[j]=Z(v[j])*b-Z(a)*rows[i][j];
                q=gcd(q,t[j]);
            }
            if(!q)return;
            for(int j=i+1;j<d;j++){
                Z y=t[j]/q;
                assert(abs(y)<=100000000);
                v[j]=int(y);
            }
        }
    }
};
int eval(const V& p,const V& f){
    Z q=0;
    for(int j=0;j<=B;j++)q+=Z(p[j])*f[j];
    assert(abs(q)<100000000);
    return int(q);
}
struct Poly{
    vector<V> vs,faces;
    int dim,idx[B];
    Poly(int p,int q){
        dim=0;
        for(int i=0;i<r;i++)if(i!=p&&i!=q)idx[dim++]=i;
        assert(dim==r-2);
        int size=S-accumulate(lb,lb+r,0);
        assert(size>=0);
        V x0{};x0[B]=1;
        vs.push_back(x0);
        V sum{};sum[B]=-size;
        for(int i=0;i<dim;i++){
            V row{};row[i]=-1;
            faces.push_back(row);
            sum[i]=1;
            if(size){
                V v=x0;v[i]=size;
                vs.push_back(v);
            }
        }
        faces.push_back(sum);
    }
    Point lift(const V& v) const {
        Point p{};
        p[R]=v[B];
        for(int j=0;j<r;j++)p[j]=lb[j]*p[R];
        for(int j=0;j<dim;j++)p[idx[j]]+=v[j];
        return p;
    }
    bool adjacent(const V& x,const V& y)const{
        if(dim==1)return true;
        int d=0;
        V a[B]{};
        for(const auto& f:faces)if(!eval(x,f)&&!eval(y,f)){
            V u=f;
            for(int i=0;i<dim;i++)if(u[i]){
                if(!a[i][i]){
                    a[i]=u;
                    if(++d==dim-1)return true;
                    break;
                }
                for(int j=i+1;j<dim;j++){
                    Z t=Z(u[j])*a[i][i]-Z(u[i])*a[i][j];
                    assert(abs(t)<100000000);
                    u[j]=int(t);
                }
            }
        }
        return false;
    }
    void clip(const V& f){
        vector<int> val;
        vector<V> nv;
        for(auto &v:vs){
            int q=eval(v,f);
            val.push_back(q);
            if(q<=0)nv.push_back(v);
        }
        assert(nv.size()<vs.size());
        if(!nv.empty())for(int i=0;i<(int)vs.size();i++)if(val[i]<0)
        for(int j=0;j<(int)vs.size();j++)if(val[j]>0){
            if(!adjacent(vs[i],vs[j]))continue;
            V t{};
            Z h[B+1],g=0;
            for(int k=0;k<=B;k++){
                h[k]=Z(val[j])*vs[i][k]-Z(val[i])*vs[j][k];
                g=gcd(g,h[k]);
            }
            assert(g>0);
            for(int k=0;k<=B;k++){
                assert(abs(h[k]/g)<1000000);t[k]=int(h[k]/g);
            }
            if(find(nv.begin(),nv.end(),t)==nv.end())nv.push_back(t);
        }
        vs.swap(nv);
        faces.push_back(f);
    }
};

// Ground is vertex r. A forest with no restrictions is a spanning tree
// on J+ground. The mixed term for subset C uses two independent trees,
// one on C, the other on ground and all vertices outside C.
struct Edge{
    int i,j,cost;
    void inc(Row& row,int z)const{
        row[i]+=z;
        if(j!=r){row[j]+=z;row[at(i+2,j+2)]-=z;}
    }
};
struct Range{
    Edge e[R*(R+1)/2];
    int length=0;
    int full=(1<<(r+1))-1;
    const Point& p;
    int den,base,large;
    Range(const Point& v):p(v),den(v[R]),base(2*accumulate(v.begin(),v.begin()+r,0)-S*den),large(0){
        for(int i=0;i<r;i++){
            e[length++]={i,r,p[i]};
            if(p[i]>=den*w)large|=1<<i;
            for(int j=0;j<i;j++)e[length++]={i,j,p[i]+p[j]-den*hh[i+2][j+2]};
        }
        sort(e,e+length,[](auto &x,auto &y){return x.cost<y.cost;});
    }
    // Groups must be made into trees separately. Returns both trees.
    int tree(int group,int& bits)const{
        int comp[A];
        iota(comp,comp+A,0);
        int sum=0,edges=r-(group!=0);
        bits=0;
        for(int k=0;k<length&&edges;k++){
            const Edge& t=e[k];int i=t.i,j=t.j;
            if(((group>>i)^(group>>j))&1)continue;
            int x=comp[i],y=comp[j];
            if(x==y)continue;
            for(int h=0;h<=r;h++)if(comp[h]==x)comp[h]=y;
            sum+=t.cost;edges--;bits|=1<<k;
        }
        assert(!edges);return sum;
    }
    // Active choices of the two contacts in the non-ground component.
    int choose(int group,int mark,int& choices)const{
        int best=-1000000000;
        choices=0;
        for(int j=group;j;j&=j-1){
            int v=__builtin_ctz(j),val=hh[mark][v+2]*den-p[v];
            if(val>best){best=val;choices=1<<v;}
            else if(val==best)choices|=1<<v;
        }
        return best;
    }
    bool cut(const Poly& poly,V& plane)const{
        int bits;
        int val=base-tree(0,bits),u=0,v=0;
        if(val<=0){
            for(int group=large;group;group=(group-1)&large){
                int cost=tree(group,bits);
                val=base-cost+choose(group,0,u)+choose(group,1,v)-(marka+markb+w)*den;
                if(val>0)break;
            }
            if(val<=0)return false;
        }
        // Recover the affine row of the violated term, with the lower
        // bounds absorbed in its constant term.
        Row q{};
        fill(q.begin(),q.begin()+r,2);
        for(int t=bits;t;t&=t-1)e[__builtin_ctz(t)].inc(q,-1);
        if(u){q[__builtin_ctz(u)]--;q[__builtin_ctz(v)]--;}
        int k=val;
        for(int i=0;i<poly.dim;i++){
            int j=poly.idx[i];plane[i]=q[j];
            k-=q[j]*(p[j]-den*lb[j]);
        }
        assert(k%den==0);
        plane[B]=k/den;
        return true;
    }
    int used=0;
    Rank basis;
    void see(int i,int j){used|=1<<offset(i,j);}
    void edge_use(int k){if(e[k].j!=r)see(e[k].i+2,e[k].j+2);}
    void tie(Row x,const Row& y){for(int j=0;j<nv;j++)x[j]-=y[j];basis.add(x,nv);}
    // Fundamental paths in the chosen trees determine all one-edge exchanges.
    void exchanges(int group,int bits){
        int comp[A],path[A][A]{};
        iota(comp,comp+A,0);
        for(int t=bits;t;t&=t-1){
            int k=__builtin_ctz(t);
            const Edge& u=e[k];
            int x=comp[u.i],y=comp[u.j];
            assert(x!=y);edge_use(k);
            for(int i=0;i<=r;i++)if(comp[i]==x)
                for(int j=0;j<=r;j++)if(comp[j]==y)
                    path[i][j]=path[j][i]=path[i][u.i]|path[u.j][j]|(1<<k);
            for(int i=0;i<=r;i++)if(comp[i]==x)comp[i]=y;
        }
        for(int k=0;k<length;k++)if(!(bits>>k&1)){
            const Edge& v=e[k];
            if(((group>>v.i)^(group>>v.j))&1)continue;
            int bit=path[v.i][v.j];
            assert(bit);
            for(int t=bit;t;t&=t-1){
                auto &u=e[__builtin_ctz(t)];
                assert(u.cost<=v.cost);
                if(u.cost!=v.cost)continue;
                edge_use(k);
                Row q{};u.inc(q,1);v.inc(q,-1);
                basis.add(q,nv);
            }
        }
    }
    Row contact(int mark,int choices,bool constant){
        bool have=constant;
        Row first{};
        for(int s=choices;s;s&=s-1){
            int i=__builtin_ctz(s);
            Row q{};q[i]=-1;q[at(mark,i+2)]=1;
            see(mark,i+2);
            if(!have){first=q;have=true;}
            else tie(q,first);
        }
        assert(have);
        return first;
    }
    bool active(){
        for(int i=0;i<r;i++)if(!p[i]){
            Row q{};q[i]=1;basis.add(q,nv);
        }
        for(int mark=0;mark<2;mark++){
            int goal=mark?markb:marka;
            int c;
            int x=choose((1<<r)-1,mark,c);
            assert(x<=goal*den);
            if(x<goal*den){if(goal)return false;continue;}
            contact(mark,c,goal==0);
        }
        int d;
        int dd=base-tree(0,d);
        assert(dd<=0);
        if(dd<0)return false;
        exchanges(0,d);
        Row ref{};
        bool found=hh[0][1]==marka+markb+w;
        if(found){
            for(int t=d;t;t&=t-1)e[__builtin_ctz(t)].inc(ref,-1);
            ref[at(0,1)]=1;see(0,1);
        }
        for(int group=large;group;group=(group-1)&large){
            int bits,u,v;
            int x=base-tree(group,bits)+choose(group,0,u)+choose(group,1,v)-(marka+markb+w)*den;
            assert(x<=0);
            if(x<0)continue;
            exchanges(group,bits);
            Row q=contact(0,u,false),q2=contact(1,v,false);
            for(int j=0;j<nv;j++)q[j]+=q2[j];
            for(int t=bits;t;t&=t-1)e[__builtin_ctz(t)].inc(q,-1);
            if(found)tie(q,ref);
            else{found=true;ref=q;}
        }
        return found;
    }
    bool rank(const Lab& lab,const Masks& masks)const{
        int rep[K];
        fill(rep,rep+K,-1);
        Rank mat;
        int dim=r+masks.size();
        for(int t=0;t<(int)masks.size();t++){
            int l=masks[t];bool ok=false;
            for(int g=used;g;g&=g-1){
                int k=__builtin_ctz(g);
                int i=1;while(i*(i+1)/2<=k)i++;
                int j=k-i*(i-1)/2;
                assert(i<n&&j<i);
                if(!(l>>i&1)||!(l>>j&1)||hh[i][j]!=lab.h[l])continue;
                ok=true;
                if(rep[k+r]<0)rep[k+r]=r+t;
                else{
                    Row row{};row[rep[k+r]]=1;row[r+t]=-1;
                    mat.add(row,dim);
                }
            }
            if(!ok)return false;
        }
        for(int k=0;k<nv;k++)if(basis.rows[k][k]){
            const Row& q=basis.rows[k];
            Row row{};
            for(int i=0;i<r;i++)row[i]=q[i];
            for(int i=r;i<nv;i++)if(q[i]){
                assert(rep[i]>=r);
                row[rep[i]]+=q[i];
            }
            mat.add(row,dim);
        }
        assert(mat.rank<dim);
        return mat.rank==dim-1;
    }
};

Z trials=0,nclips=0,ngood=0,valid=0,slices=0,matches=0,expanded=0;
using Hit=pair<Point,int>;
vector<Hit> solve(const Lab& lab,const Masks& masks){
    set<Point> good;
    for(int i=0;i<r;i++)if(!lb[i])for(int j=0;j<i;j++)if(!lb[j]){
        slices++;
        Poly poly(i,j);
        for(int k=0;k<(int)poly.vs.size();){
            auto p=poly.lift(poly.vs[k]);
            if(good.count(p)){k++;continue;}
            Range a(p);
            V f{};
            trials++;
            if(a.cut(poly,f)){
                assert(eval(poly.vs[k],f)>0);
                nclips++;
                poly.clip(f); // vertices before k already satisfy every inequality
            }else{
                good.insert(p);
                k++;
            }
        }
    }
    vector<Hit> ret;
    for(const auto& x:good){
        Range a(x);
        ngood++;
        if(!a.active())continue;
        valid++;
        if(!a.rank(lab,masks))continue;
        ret.push_back({x,a.used});
    }
    return ret;
}
#ifndef TREE_GROUND_LIB
int main(int argc,char**argv){
    ios::sync_with_stdio(false);cin.tie(nullptr);
    init();
    assert(argc==2);
    ifstream f(argv[1]);
    assert(f.good());
    string line;int id;
    Z all=0,pre=0;
    while(getline(f,line)){
        if(line.size()<2||line[0]!='X')continue;
        istringstream is(line);
        char type;int q;Z count;
        is>>type>>id>>count;
        Masks masks;
        while(is>>q)masks.push_back(q);
        assert(is.eof());
        const auto& lab=prof.at(id);
        all++;
        if(!screen(lab,masks))continue;
        pre++;
        auto hit=solve(lab,masks);
        for(auto &[p,u]:hit){
            matches++;expanded+=count;
            cout<<"X "<<id<<' '<<count<<' '<<u;
            for(int j=0;j<r;j++)cout<<' '<<p[j];
            cout<<' '<<p[R];
            for(int v:masks)cout<<' '<<v;
            cout<<'\n';
        }
        if(pre%10000==0)cerr<<id<<' '<<pre<<' '<<slices<<' '<<trials<<' '<<matches<<' '<<double(clock())/CLOCKS_PER_SEC<<endl;
    }
    cout<<"S "<<n<<' '<<all<<' '<<pre<<' '<<slices<<' '<<trials<<' '<<nclips<<' '<<ngood<<' '<<valid<<' '<<matches<<' '<<expanded<<endl;
}
#endif
