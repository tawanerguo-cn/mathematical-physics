// Reconstruct all edges and retain both roots and both detector endpoints.
#if defined(__GNUC__)
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wreturn-type"
#endif
#define main single_virtual_entry
#include "single_virtual.cpp"
#undef main
#if defined(__GNUC__)
#pragma GCC diagnostic pop
#endif
#include <numeric>
#include <tuple>
#include <queue>
#include <functional>
#include <sstream>
#ifdef NDEBUG
#error "keep assertions on for geometry checks"
#endif

#define TREE_GROUND_LIB
namespace gf {
#include "grounded.cpp"
}
namespace m10 {
constexpr int ALL=(1<<14)-1;
int C(int v){return __builtin_popcount(v);}
int low(int v){assert(v);return __builtin_ctz(v);}
struct Arc {int u,v,d;};
struct Raw {
    int type, id, n, root[2], at[2][8], side;
    vector<Arc> e;
    Raw()=default;
    Raw(int t,int i,const Graph& g,int N):type(t),id(i),n(N),root{0,1},side(g.left){
        for(int s=0;s<2;s++)for(int j=0;j<n;j++)at[s][j]=g.ends[s][j];
        for(int j=0;j<20-n;j++)e.push_back({g.u[j],g.v[j],g.d[j]});
    }
    void read(istream& f){
        int v,k;
        f.read((char*)&id,4);
        n=f.get();v=f.get();root[0]=f.get();root[1]=f.get();k=f.get();
        side=(1<<v)-1;
        for(int s=0;s<2;s++)for(int j=0;j<n;j++)at[s][j]=f.get();
        for(int i=0;i<20-n;i++){
            int a=f.get(),b=f.get(),d=f.get();
            assert(a>=0&&b>=0&&a<14&&b<14&&a!=b&&d>=0&&d<=2);
            assert((i<k)==(a<v)&&(i<k)==(b<v));
            e.push_back({a,b,d});
        }
        assert(f.good());
    }
};
using Tally=map<Vec,long long>;
Tally tests;
int failures;
using Adj=array<int,14>;
struct Route {
    int mark, remote, which;
    int hard=0, physical=0, host[14]{}, depth[14]{};
    Adj soft{}, branch{};
    vector<Arc> residual;
    vector<Arc> hardedge;
    int read(const Raw& a){
        int ps=0;
        for(int s=0;s<2;s++)if(a.at[s][1]==a.at[s][a.n-1]){
            which=s;mark=a.at[s][1];remote=a.at[1-s][1];ps++;
        }
        if(ps!=1)return 1;
        int forced=0;
        for(auto e:a.e){
            bool near=e.u==mark||e.v==mark;
            if(near){if(e.d!=2)return 2;forced++;}
            if(!near&&e.d==2){residual.push_back(e);continue;}
            hardedge.push_back(e);
            if(branch[e.u]>>e.v&1)return 3;
            branch[e.u]|=1<<e.v;branch[e.v]|=1<<e.u;
        }
        if(forced!=1)return 4;
        int tags[14]{};
        for(int s=0;s<2;s++){
            int roles[]={0,2,3,a.n-1};
            for(int t=0;t<4;t++)tags[a.at[s][roles[t]]]|=1<<t;
        }
        for(int s=0;s<2;s++){
            int Q[14],p[14],len=1;
            Q[0]=a.root[s];p[Q[0]]=-1;
            hard|=1<<Q[0];
            for(int i=0;i<len;i++){
                int u=Q[i];
                for(int out=branch[u];out;out&=out-1){
                    int v=low(out);if(v==p[u])continue;
                    if(hard>>v&1)return 5;
                    hard|=1<<v;Q[len++]=v;p[v]=u;depth[v]=depth[u]+1;
                }
            }
            for(int i=len-1;i>=0;i--){
                int v=Q[i];
                host[v]|=tags[v];
                if(!host[v])return 6;
                if(p[v]>=0)host[p[v]]|=host[v];
            }
            if(host[a.root[s]]!=15)return 7;
        }
        if(C(hard)!=int(hardedge.size())+2)return 8;
        for(auto e:hardedge){
            int child=depth[e.u]>depth[e.v]?e.u:e.v;
            int v=host[child],d=child==mark?2:int(C(v)==1||v==9);
            if(e.d!=d)return 9;
        }
        for(int j=4;j<a.n-1;j++)residual.push_back({a.at[0][j],a.at[1][j],2});
        int deg[14]{};
        for(auto [u,v,d]:residual){
            soft[u]|=1<<v;soft[v]|=1<<u;deg[u]++;deg[v]++;
        }
        for(int i=0;i<14;i++){
            if(hard>>i&1){
                if(deg[i]>1||((i==remote||i==mark)&&deg[i]))return 10;
            }else if(deg[i]!=3-(i==remote))return 11;
        }
        return 0;
    }
    int cls=0, source=0, nn, leaves, inner, zeros=0, compI=0, compY=0;
    int classify(){
        nn=inner=leaves=0;
        for(int i=0;i<14;i++)if(soft[i]){
            if(host[i]){
                leaves|=1<<i;
                if(C(host[i])>1&&host[i]!=9)zeros++;
                if(host[i]==9||host[i]==1||host[i]==8)nn++;
            }else inner|=1<<i;
        }
        int mask=inner|leaves;vector<int> cells;
        while(mask){
            int w=1<<low(mask),todo=w;
            while(todo){
                int u=low(todo);todo&=todo-1;
                int now=soft[u]&~w;todo|=now;w|=now;
            }
            mask^=w;cells.push_back(w);
        }
        if(cells.size()==2){
            for(int w:cells){
                if(C(w&leaves)==2)compI=w;
                if(C(w&leaves)==3)compY=w;
            }
            if(!(compI&&compY))return 12;
            cls=4;
        }else if(cells.size()==1){
            compY=cells[0];
            if(C(leaves)==4)cls=1;
            else if(C(leaves)==3){
                int centers=0;
                for(int x=leaves;x;x&=x-1){
                    int leaf=low(x),v=low(soft[leaf]);
                    if(v==remote)v=low(soft[v]^(1<<leaf));
                    centers|=1<<v;
                }
                cls=C(centers)==3?3:2;
            }else return 13;
        }else return 14;
        source=host[remote]?0:(compI>>remote&1?2:1);
        return 0;
    }
    int line=0,boundary=0,free=0,line_kind=0,Xset=0;
    int choose(){
        for(int key:{1,2,3}){
            for(int tag:{2,4}){
                int here=0;
                for(int x=leaves;x;x&=x-1){
                    int v=low(x);if(host[v]==tag)here|=1<<v;
                }
                int count=C(here&compY), other=C(here&compI);
                if(!count||host[remote]==tag||C(compY&leaves)-count<2)continue;
                if(!other&&count==key&&key<3){
                    line=tag;boundary=here;line_kind=count;
                    free=here|(inner&compY);return 0;
                }
                if(key!=3||count!=1||other!=1)continue;
                int end=low(compI&leaves&~here),h=host[end];
                if(h==tag||!(h==1||h==2||h==4||h==8||h==9))continue;
                if(source==2&&!(h==2||h==4))continue;
                line=tag;boundary=here;line_kind=3+(source==2);
                free=here|inner;return 0;
            }
        }
        return 15;
    }
    int spectral(const Raw& a,int i)const{
        // Tri-level test using grounded connected components (see §119).
        int value=0;
        for(int s=0;s<2;s++){
            int x=a.at[s][i];
            if(!host[x])return 2;
            if(x==mark)return 2;
            if(C(host[x])==1||host[x]==9){
                if(i==a.n-1)return 2;
                if(i==2||i==3)value=max(value,1);
                else if(host[x]==2||host[x]==4)return 2;
                else value=max(value,1);
            }
        }
        if(i>3)value=max(value,1);
        return value;
    }
};
// First fourteen bytes: vertex roles in canonical order. The next four
// mark the two roots and the hard detector. P and W have fixed indices.
using Full=array<Byte,54>;
struct Class {
    int cls,source,boundary,free,kind,zero;
    map<int,array<int,4>> masks;  // side bits -> type,ordinal,relabel,frequency
};
unordered_map<Full,Class,Hash> families;

int convert(int mask,const int* f){
    int v=0;
    for(int x=mask;x;x&=x-1)v|=1<<f[low(x)];
    return v;
}
void add(const Raw&a,const Route&g,int reverse,int relabel){
    int pos[14],tag[14],index[14],side=a.side^(reverse?ALL:0),rest=0;
    iota(index,index+14,0);
    for(int i=0;i<14;i++){
        int h=g.host[i];
        int left=side>>i&1;
        int role=h;
        int step=g.depth[i];
        if(i==g.mark){role=0;step=0;}
        else if(i==g.remote){role=1;step=0;}
        else if(!h){role=200;rest++;}
        else if(!g.soft[i])role=2+h+16*left;
        else if(h==2||h==4){role=40+h;if(!left)step=50-step;}
        else role=60+h+16*left;
        tag[i]=role;
        pos[i]=step;
    }
    sort(index,index+14,[&](int i,int j){
        return make_tuple(tag[i],pos[i],i)<make_tuple(tag[j],pos[j],j);
    });
    assert(rest>=1&&rest<=3&&index[0]==g.mark&&index[1]==g.remote);
    for(int i=1;i<14-rest;i++)
        assert(tag[index[i]]!=tag[index[i-1]]||pos[index[i]]!=pos[index[i-1]]);
    Full best;best.fill(255);
    int bm=0,bound=0,free=0;
    do{
        int f[14];Full v{};
        for(int i=0;i<14;i++){f[index[i]]=i;v[i]=tag[index[i]];}
        for(int i=0;i<2;i++){v[14+i]=f[a.root[i^reverse]];v[16+i]=f[a.at[i^reverse][0]];}
        int code[18],num=0;
        auto pack=[&](int i,int j,int d){
            code[num++]=Graph::paircode(f[i],f[j])*4+d;
        };
        for(auto [i,j,d]:a.e)pack(i,j,d);
        for(int i=2;i<a.n;i++)pack(a.at[0][i],a.at[1][i],g.spectral(a,i));
        assert(num==18);
        sort(code,code+18);
        for(int i=0;i<18;i++){v[18+i*2]=code[i]/4;v[19+i*2]=code[i]%4;}
        int z=convert(side,f);
        if(v<best||(v==best&&z<bm)){
            bm=z;best=v;
            bound=convert(g.boundary,f);free=convert(g.free,f);
        }
    }while(next_permutation(index+14-rest,index+14));
    if(free&2)free|=1;
    auto [it,created]=families.try_emplace(best);
    Class& group=it->second;
    if(created){
        group.cls=g.cls;group.source=g.source;
        group.free=free;group.boundary=bound;
        group.kind=g.line_kind;group.zero=g.zeros;
    }else{
        assert(group.cls==g.cls&&group.source==g.source&&group.free==free&&group.boundary==bound);
        assert(group.kind==g.line_kind&&group.zero==g.zeros);
    }
    auto& data=group.masks[bm];
    if(!data[3])data={a.type,a.id,2*reverse+relabel,0};
    assert(data[0]==a.type);
    data[3]++;
}
struct Bare{
    int root[2],h[2],s[2],m=0;
    int nb[14][3]{},deg[14]{},a[18],b[18];
    void join(int u,int v){
        nb[u][deg[u]++]=v;nb[v][deg[v]++]=u;
    }
    void edge(int u,int v){a[m]=u;b[m++]=v;join(u,v);}
    void fill(){
        assert(m==18);
        join(h[0],h[1]);join(s[0],s[1]);
        for(int i=0;i<14;i++)assert(deg[i]==3-(i==root[0]||i==root[1]));
    }
    Key canon(int flip)const{
        int order[14],color[14]{};
        for(int j=0;j<2;j++){
            color[root[j]]|=1<<j;color[h[j]]|=4<<j;color[s[j^flip]]|=16<<j;
        }
        iota(order,order+14,0);
        int count=0,len[14];
        for(;;){
            unsigned label[14];
            for(int i=0;i<14;i++){
                int x=color[nb[i][0]]+1,y=color[nb[i][1]]+1;
                int z=deg[i]==3?color[nb[i][2]]+1:0;
                if(x>y)swap(x,y);if(y>z)swap(y,z);if(x>y)swap(x,y);
                label[i]=((color[i]*128+x)*128+y)*128+z;
            }
            sort(order,order+14,[&](int i,int j){
                return label[i]==label[j]?i<j:label[i]<label[j];
            });
            int k=0;
            for(int i=0;i<14;i++){
                if(!i||label[order[i]]!=label[order[i-1]])len[k++]=i;
                color[order[i]]=k-1;
            }
            if(k==count){len[0]=0;break;}
            count=k;
        }
        Key best;best.fill(255);
        for(;;){
            int f[14];for(int i=0;i<14;i++)f[order[i]]=i;
            Key v{};v[0]=f[root[0]];v[1]=f[root[1]];
            v[2]=f[h[0]]*16+f[h[1]];v[3]=f[s[flip]]*16+f[s[1-flip]];
            for(int i=0;i<18;i++)v[4+i]=Graph::paircode(f[a[i]],f[b[i]]);
            sort(v.begin()+4,v.end());best=min(best,v);
            int j=0;
            for(;j<count;j++)if(next_permutation(order+len[j],order+(j+1<count?len[j+1]:14)))break;
            if(j==count)break;
        }
        return best;
    }
};
struct Summary{
    int total[3]{},shapes[3]{};
    array<int,4> first[3]{};
    void see(int i,int code,const array<int,4>& x){
        if(!total[i])first[i]=x;
        total[i]++;shapes[i]|=1<<code;
    }
};
map<Key,Summary> basegroups;
void note_near(const Raw& a){
    Bare b;
    for(int j=0;j<2;j++){b.root[j]=a.root[j];b.h[j]=a.at[j][0];b.s[j]=a.at[j][1];}
    for(auto [x,y,d]:a.e)b.edge(x,y);
    for(int i=2;i<a.n;i++)b.edge(a.at[0][i],a.at[1][i]);
    b.fill();
    for(int j=0;j<2;j++){
        if(j){swap(b.root[0],b.root[1]);swap(b.h[0],b.h[1]);swap(b.s[0],b.s[1]);}
        basegroups[b.canon(0)].see(2,0,{a.type,a.id,j,0});
    }
}
void note_wide(const Full& k,const Class& g){
    Bare b;
    for(int j=0;j<2;j++){b.root[j]=k[14+j];b.h[j]=k[16+j];b.s[j]=j;}
    for(int i=0;i<18;i++)b.edge(k[18+2*i]/16,k[18+2*i]%16);
    b.fill();
    for(int j=0;j<2;j++){
        Key z=b.canon(j);
        for(auto [s,x]:g.masks)if((s>>j&1)){
            basegroups[z].see(j,3*(g.cls-1)+g.source+1,x);
        }
    }
}
void auditbase(){
    ofstream ov("overlap",ios::binary);
    for(auto& [k,t]:basegroups){
        int code=int(t.total[0]>0)+2*int(t.total[1]>0)+4*int(t.total[2]>0);
        tests[{100,code}]++;
        tests[{101,code,t.shapes[0],t.shapes[1]}]++;
        if(code==3||code>=5){
            ov.write((const char*)k.data(),22);
            for(int x:t.total)ov.write((const char*)&x,4);
            for(int x:t.shapes)ov.write((const char*)&x,4);
            for(auto x:t.first)for(int y:x)ov.write((const char*)&y,4);
        }
    }
    assert(ov.good());
}

int phaseCheck(const Full& k,const Class& grp,int s){
    if((s&3)!=1&&(s&3)!=2)return 0;
    // B leaves run from left to right in increasing canonical order.
    bool right=false;
    for(int t=grp.boundary;t;t&=t-1){
        if(s&(t&-t)){if(right)return 0;}else right=true;
    }
    Adj a{};
    for(int j=0;j<18;j++){
        int u=k[18+2*j]/16, v=k[18+2*j]%16;
        a[u]|=1<<v;a[v]|=1<<u;
    }
    for(int j=0;j<2;j++){
        int valid=j?s^ALL:s;
        int seen=1<<k[14+j],todo=seen;
        assert((valid&seen)&&(valid>>k[16+j]&1));
        while(todo){
            int u=low(todo);todo&=todo-1;
            int more=a[u]&valid&~seen;todo|=more;seen|=more;
        }
        if(seen!=valid)return 1;
    }
    return 2;
}
struct Merit{
    // Rebuild U and all two-forest masks on the original internal edges.
    struct Link{int u,v,d;};
    struct Term{int mask,d,complement;};
    static constexpr int full=(1<<14)-1;
    int n=2, graph=0, ne=0, H=0, peak=-1, base=0,dim;
    int root[2],at[2][8], order[8]{}, all, left;
    Link edges[15]; vector<Term> terms;
    vector<int> highs;
    int parts(int rem,int extra=0)const{
        int comp[14];for(int j=0;j<14;j++)comp[j]=1<<j;
        for(int u=all&~(rem|extra);u;u&=u-1){
            auto [a,b,d]=edges[low(u)];
            if(comp[a]==comp[b])return -1;
            int join=comp[a]|comp[b];
            for(int h=join;h;h&=h-1)comp[low(h)]=join;
        }
        return full^(comp[root[0]]|comp[root[1]]);
    }
    void span(int mask,int d,int start,int needed){
        if(needed){
            for(int i=start;i<=ne-needed;i++)span(mask|(1<<i),d+edges[i].d,i+1,needed-1);
            return;
        }
        if(parts(mask))return;
        if(d>peak){peak=d;highs.clear();}
        if(d==peak)highs.push_back(mask);
    }
    void forests(int mask,int d,int start,int needed){
        if(needed){
            for(int i=start;i<=ne-needed;i++)forests(mask|(1<<i),d+edges[i].d,i+1,needed-1);
            return;
        }
        int sub=parts(mask);
        if(sub<0)return;
        assert(sub);
        int m=0;
        for(int i=0;i<n;i++)if((sub>>at[0][i]|sub>>at[1][i])&1)m|=1<<i;
        if(C(m)<2)return;
        terms.push_back({m,d-peak,mask});
    }
    void init(const Full& k,int s){
        root[0]=k[14];root[1]=k[15];left=s;
        at[0][0]=k[16];at[1][0]=k[17];
        at[0][1]=!(s&1);at[1][1]=1-at[0][1];
        order[1]=1;
        for(int i=0;i<18;i++){
            int u=k[18+2*i]/16,v=k[18+2*i]%16,d=k[19+2*i];
            if((s>>u^s>>v)&1){
                if(!(s>>u&1))swap(u,v);
                assert(n<8);at[0][n]=u;at[1][n]=v;order[n++]=(d==2);
            }else{assert(ne<15);edges[ne++]={u,v,d};}
        }
        assert(ne==20-n&&n>=5);
        assert(accumulate(order+2,order+n,0)==n-4);
        all=(1<<ne)-1;
        span(0,0,0,8-n);
        assert(peak==2*(8-n));
        forests(0,0,0,9-n);
        dim=n-2+ne+1;assert(dim==19);
    }
    void linear(gf::Row& x,int mask,int y)const{
        for(int u=mask;u;u&=u-1)x[n-2+low(u)]+=y;
    }
    int verify(const Full& k,int s){
        init(k,s);
        gf::n=n;gf::r=n-2;gf::m=(1<<n)-1;gf::nv=gf::r+n*(n-1)/2;
        gf::marka=0;gf::markb=1;gf::w=1;gf::S=7-peak;
        gf::Point c{};c[gf::R]=1;
        for(int i=2;i<n;i++)c[i-2]=order[i];
        for(int i=0;i<n;i++)for(int j=0;j<i;j++)gf::hh[i][j]=gf::hh[j][i]=0;
        terms.push_back({gf::m,0,(1<<ne)|highs[0]});
        for(auto [m,d,t]:terms)for(int u=m;u;u&=u-1)for(int h=u&(u-1);h;h&=h-1){
            int i=low(u),j=low(h);
            gf::hh[i][j]=gf::hh[j][i]=max(gf::hh[i][j],d);
        }
        if(gf::hh[0][1]>2)return 101;
        for(int i=2;i<n;i++){
            if(gf::hh[0][i]>order[i]||gf::hh[1][i]>order[i]+1)return 102;
            gf::lb[i-2]=0;
        }
        gf::Range scan(c);gf::V f{};
        gf::Poly box(0,1);
        if(scan.cut(box,f))return 103;
        if(!scan.active())return 104;
        gf::Rank mat;gf::Row rep[28];int seen=0;
        for(int u:highs){
            gf::Row x{};linear(x,u,1);linear(x,highs[0],-1);mat.add(x,dim);
        }
        for(auto [m,d,t]:terms)for(int u=m;u;u&=u-1)for(int h=u&(u-1);h;h&=h-1){
            int i=low(u),j=low(h),z=gf::offset(i,j);
            if(!(scan.used>>z&1)||d!=gf::hh[i][j])continue;
            gf::Row q{};linear(q,t,1);linear(q,highs[0],-1);
            if(seen>>z&1){
                for(int x=0;x<dim;x++)q[x]-=rep[z][x];
                mat.add(q,dim);
            }else{rep[z]=q;seen|=1<<z;}
        }
        assert(scan.used==seen);
        for(int t=0;t<gf::nv;t++){
            auto& q=scan.basis.rows[t];if(!q[t])continue;
            gf::Row x{};
            for(int j=0;j<gf::r;j++)x[j]=q[j];
            for(int j=gf::r;j<gf::nv;j++)if(q[j]){
                assert(seen>>(j-gf::r)&1);
                for(int i=gf::r;i<dim;i++)x[i]+=q[j]*rep[j-gf::r][i];
            }
            mat.add(x,dim);
        }
        assert(mat.rank<dim);
        int defect=dim-mat.rank;
        int pure=0;
        for(int j=0;j<gf::r;j++)if(!mat.rows[j][j])pure++;
        gf::Row axis{};axis[dim-1]=1;mat.add(axis,dim);
        return defect+10*(dim-mat.rank==defect-1)+20*pure;
    }
};
int absent(const Full& k,int s){
    Adj frontier{},legs{};int cut=0;
    auto arc=[&](int i,int j){
        if((s>>i^s>>j)&1){legs[i]++;legs[j]++;cut++;}
        else{frontier[i]|=1<<j;frontier[j]|=1<<i;}
    };
    for(int i=0;i<18;i++)arc(k[18+2*i]/16,k[18+2*i]%16);
    arc(0,1);arc(k[16],k[17]);
    int defect=0;
    for(int t=0;t<18;t++){
        int a=k[18+2*t]/16,b=k[18+2*t]%16,d=k[19+2*t];
        if((s>>a^s>>b)&1)continue;
        if((t&&k[18+2*t]==k[16+2*t])||(t<17&&k[18+2*t]==k[20+2*t]))continue;
        int seen=1<<a,todo=seen;
        while(todo){
            int u=low(todo);todo&=todo-1;
            int f=frontier[u]&~seen;
            if(u==a)f&=~(1<<b);
            todo|=f;seen|=f;
        }
        if(seen>>b&1)continue;
        int side=(s>>a&1)?s:ALL^s;
        int r=side==s?k[14]:k[15];
        if(seen>>r&1)seen^=side;
        int count=0;for(int g=seen;g;g&=g-1)count+=legs[low(g)];
        if(count<=1)return 10+cut;
        if(count==cut&&d)defect=20;
    }
    return defect+cut;
}
void close(){
    long long n=0;
    ofstream archive("routes",ios::binary);
    auto out=[&](unsigned long long x,int n){
        for(int i=0;i<n;i++){archive.put(x&255);x>>=8;}
        assert(!x);
    };
    vector<Full> keys;
    for(auto& e:families)keys.push_back(e.first);
    sort(keys.begin(),keys.end());out(keys.size(),4);
    for(auto& k:keys){
        auto& g=families.at(k);
        archive.write((const char*)k.data(),54);
        for(int x:{g.cls,g.source,g.kind,g.zero})out(x,1);
        out(g.boundary,2);out(g.free,2);out(g.masks.size(),1);
        vector<int> extras;
        set<int> fixed;
        for(auto [m,c]:g.masks){
            assert(phaseCheck(k,g,m)==2);
            int rank=Merit().verify(k,m);
            if(rank!=1){cerr<<"bad rank "<<rank<<" "<<c[0]<<" "<<c[1]<<endl;abort();}
            assert(c[0]<128&&c[1]<1<<21&&c[2]<4&&c[3]>0&&c[3]<16);
            out(m|(1ULL*c[0]<<14)|(1ULL*c[1]<<21)|(1ULL*c[2]<<42)|(1ULL*c[3]<<44),6);
            fixed.insert(m&~g.free);
            tests[{91,c[0],g.cls,g.source,g.kind}]+=1;
        }
        for(int stem:fixed){
            int good=0,miss=0,no=0;
            for(int u=g.free;;u=(u-1)&g.free){
                int m=stem|u, chk=phaseCheck(k,g,m);
                if(chk==2){
                    if(g.masks.count(m))good++;
                    else {
                        miss++;
                        int bad=absent(k,m);
                        tests[{96,g.cls,g.source,g.kind,bad}]++;
                        int ans=Merit().verify(k,m);
                        assert(ans>=2&&ans<=4);
                        tests[{97,g.cls,g.source,g.kind,bad,ans}]++;
                        extras.push_back(m+((ans-2)<<14)+((bad>10)<<16));
                    }
                }else if(chk==1)no++;
                if(!u)break;
            }
            tests[{92,g.cls,g.source,g.kind,(miss>0)}]++;
            tests[{93,g.cls,g.source,g.kind}]+=good;
            tests[{94,g.cls,g.source,g.kind}]+=miss;
            tests[{95,g.cls,g.source,g.kind}]+=no;
            n+=good;
        }
        sort(extras.begin(),extras.end());
        out(extras.size(),1);
        for(int y:extras)out(y,3);
    }
    assert(archive.good());
    cerr<<"families "<<families.size()<<" masks "<<n<<endl;
}
// Canonical coloured two-sided incidence list for comparison to §105.
// Roots and measured edge names are fixed, the two recoil labels can swap.
using NearKey=array<int,23>;
map<NearKey,array<int,6>> near_tables;
NearKey cutkey(const Raw& a,bool real){
    int col[14]{},ad[14][3]{},deg[14]{};
    for(int side=0;side<2;side++){
        col[a.root[side]]=1;
        for(int i=0;i<a.n;i++){
            int c=i<2?2+i:(i<4?4:(a.n==6&&!real&&i==4?5:6));
            col[a.at[side][i]]+=1<<(c+1);
        }
    }
    auto put=[&](int x,int y,int mark){
        ad[x][deg[x]++]=mark*16+y;
        ad[y][deg[y]++]=mark*16+x;
    };
    for(auto [x,y,d]:a.e)put(x,y,d);
    for(int j=0;j<a.n;j++){
        int c=j<2?3+j:(j<4?5:(a.n==6&&!real&&j==4?6:7));
        put(a.at[0][j],a.at[1][j],c);
    }
    int order[14],starts[14],lens[14],n=0;
    iota(order,order+14,0);
    for(;;){
        array<int,4> label[14]{};
        for(int j=0;j<14;j++){
            label[j][0]=col[j];
            for(int t=0;t<deg[j];t++){
                int x=ad[j][t];
                label[j][t+1]=1+(x/16)*2048+col[x%16];
            }
            sort(label[j].begin()+1,label[j].end());
        }
        sort(order,order+14,[&](int i,int j){return make_pair(label[i],i)<make_pair(label[j],j);});
        int k=0;
        for(int t=0;t<14;t++){
            int j=order[t];
            if(!t||label[j]!=label[order[t-1]]){starts[k]=t;lens[k++]=0;}
            col[j]=k-1;lens[k-1]++;
        }
        if(k==n)break;
        n=k;
    }
    NearKey best;best.fill(999999);
    while(true){
        int f[14];
        for(int t=0;t<14;t++)f[order[t]]=t;
        NearKey val{};val[0]=real;
        val[1]=Graph::paircode(f[a.root[0]],f[a.root[1]]);
        val[2]=a.n;
        int used=3;
        for(int i=0;i<14;i++)for(int j=0;j<deg[i];j++){
            int t=ad[i][j];if(i>t%16)continue;
            val[used++]=Graph::paircode(f[i],f[t%16])+256*(t/16);
        }
        assert(used==23);sort(val.begin()+3,val.end());
        best=min(val,best);
        int j=0;
        while(j<n&&!next_permutation(order+starts[j],order+starts[j]+lens[j]))j++;
        if(j==n)break;
    }
    return best;
}
void compare_near(const Raw& a){
    int j=a.type>=40?3:0;
    auto& row=near_tables[cutkey(a,a.type==21||a.type==40)];
    if(!row[j]){row[j]=a.type;row[j+1]=a.id;}
    row[j+2]++;
}

void process(const Raw& a){
    Route g{};
    int v=g.read(a);if(!v)v=g.classify();
    if(!v)v=g.choose();
    tests[{a.type,v,v?0:g.cls,v?0:g.source}]++;
    if(v){
        if(a.type<40||a.type>=70)note_near(a);
        if(a.type>=20&&a.type<44)compare_near(a);
        return;
    }
    for(int ii=4;ii<a.n;ii++)assert(g.spectral(a,ii)==2);
    int labels=0,I=0,zero=0;
    for(int e=g.leaves;e;e&=e-1){
        int v=low(e),h=g.host[v];
        int z=(h==1||h==8||h==9)?1:((h==2||h==4)?h:8);
        if(g.compY>>v&1){labels|=z;zero+=(z==8);}else I|=z;
    }
    tests[{99,g.cls,g.source,g.line_kind,labels,I,zero,(g.source==0?g.host[g.remote]:0)}]++;
    tests[{90,a.type,g.cls,g.source,g.line_kind}]++;
    add(a,g,0,0);add(a,g,1,0);
    if(a.type==20){
        Raw b=a;for(int i=0;i<2;i++)swap(b.at[i][2],b.at[i][3]);
        Route h{};assert(!h.read(b)&&!h.classify()&&!h.choose());
        add(b,h,0,1);add(b,h,1,1);
    }
}

void high(istream& s){
    Profile p{};p.n=8;p.read(s);assert(p.id==41||p.id==36);
    int lines,total,j=0;s>>lines>>total;
    for(int t=0;t<lines;t++){
        string str;s>>str;vector<Byte> word;
        for(int i=0;i<int(str.size());i+=2)
            word.push_back(16*hexval(str[i])+hexval(str[i+1]));
        for(int i=10;i<int(word.size());i+=3,j++){
            assert(!word[i+2]);
            Tree x,y;x.unpack(word.data(),word[i]);y.unpack(word.data()+5,word[i+1]);
            Graph g(x.arm(),y.arm(),p);
            if(p.id==41)process(Raw(8,j,g,8));else note_near(Raw(81,j,g,8));
        }
    }
    assert(j==total);
    Profile r{};r.n=7;r.read(s);assert(r.id==6||r.id==3);
    int na,ns,nh;s>>na>>ns>>nh>>total;
    vector<Arm> arms(na);for(auto& x:arms)x.read(s);
    vector<Vec> sets(ns);
    for(auto& x:sets){int z;s>>z;x.resize(z);for(int& i:x)s>>i;}
    j=0;
    for(int u=0;u<nh;u++){
        int a,b,M,q;s>>a>>b>>M;
        for(int i=2;i<7;i++)s>>r.c[i];s>>q;assert(q==1);
        if(M!=2){j+=sets[a].size()*sets[b].size();continue;}
        for(int x:sets[a])for(int y:sets[b]){
            auto& t=arms[y];int first=0,last=int(t.d.size())-1;
            while(t.d[first]!=2)first++;
            while(t.d[last]!=2)last--;
            int cap=accumulate(t.g.begin()+first,t.g.begin()+last,0);
            Graph g(arms[x],t,r);
            if(r.id==6)process(Raw(cap==66?71:7,j++,g,7));else note_near(Raw(74,j++,g,7));
        }
    }
    assert(j==total&&s.good());
}
void run(){
    ifstream s("low",ios::binary);
    while(s.peek()!=EOF){
        Raw a;a.type=s.get();a.read(s);process(a);
    }
    ofstream ng("near",ios::binary);
    for(auto& [k,a]:near_tables){
        assert(a[0]&&a[3]);
        for(int v:a)ng.write((const char*)&v,4);
        tests[{98,a[0],a[3],a[2],a[5]}]++;
    }
    ifstream f("high");high(f);high(f);
    for(auto& [k,g]:families)note_wide(k,g);
    auditbase();
#ifndef M10_BARE_AUDIT
    close();
#endif
    for(auto& [k,v]:tests){
        for(int x:k)cout<<x<<' ';cout<<v<<'\n';
    }
}
}

#ifndef M10_CONTACTS
int main(){
    ios::sync_with_stdio(false);cin.tie(nullptr);
    m10::run();
}

#endif
