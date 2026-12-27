// Exact labelled overlap of the moving eight-particle double trees.
// The main of the included standalone enumerator is never called.
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wreturn-type"
#define main recover_pairs_entry
#include "recover_pairs.cpp"
#undef main
#pragma GCC diagnostic pop
#include <unordered_map>
using U = uint64_t;
using T = array<int,6>;
using D = array<int,18>; // six lengths per side, then the six spectator powers
using F = array<int,5>;  // R, T1, T2, D, W
using Key = pair<U,U>;

struct Action {
    int to[256], from[256];
    int rev;
};
vector<Action> actions;
struct Class {
    int id;
    U canonical;
    vector<int> ways;
};
unordered_map<U,Class> classes;
vector<T> raw;
vector<Key> items;

U pack(T p){
    sort(p.begin(),p.end());
    U a=0;
    for(int x:p)a=(a<<8)+x;
    return a;
}
U image(const T& p,int g){
    T t;
    for(int j=0;j<6;j++)t[j]=actions[g].to[p[j]];
    return pack(t);
}
T unpack(U a){
    T t;
    for(int j=5;j>=0;j--){t[j]=a&255;a>>=8;}
    return t;
}
void setup(){
    T p={2,3,4,5,6,7};
    map<T,int> pi;
    vector<T> rev;
    do{
        T inv{};
        Action g{};
        for(int j=0;j<6;j++)inv[p[j]-2]=j+2;
        for(int q=0;q<256;q++){
            int x=q&3;
            for(int j=0;j<6;j++)if(q>>(j+2)&1)x|=1<<p[j];
            g.to[q]=x;g.from[x]=q;
        }
        pi[p]=actions.size();
        rev.push_back(inv);actions.push_back(g);
    }while(next_permutation(p.begin(),p.end()));
    assert(actions.size()==720);
    for(int i=0;i<720;i++){
        int k=actions[i].rev=pi.at(rev[i]);
        for(int q=0;q<256;q++)assert(actions[k].to[q]==actions[i].from[q]);
    }
    classes.reserve(140000);
}
const Class& classify(const T& t){
    U key=pack(t);
    auto found=classes.find(key);
    if(found!=classes.end())return found->second;
    U base=key;
    for(int i=0;i<720;i++)base=min(base,image(t,i));
    auto canonical=unpack(base);
    for(int i=0;i<720;i++){
        U z=image(canonical,i);
        auto [it,newborn]=classes.try_emplace(z);
        auto& c=it->second;
        if(newborn){
            c.id=raw.size();raw.push_back(unpack(z));
            c.canonical=base;
        }
        c.ways.push_back(actions[i].rev);
    }
    assert(raw.size()<=135135 && (1<<18)>135135);
    return classes.at(key);
}

U payload(const Lab &lab,const Point &p,const T &l,const T &r,int g){
    auto &act=actions[g];
    U word=0;int shift=0;
    for(auto &v:{l,r})for(int q:v){
        int d=lab.h[act.from[q]];
        assert(d>=0 && d<=4);
        word|=U(d)<<shift;shift+=3;
    }
    for(int j=2;j<8;j++){
        int c=p[__builtin_ctz(act.from[1<<j])-2];
        assert(c>=0 && c<=2);
        word|=U(c)<<shift;shift+=3;
    }
    int m0=1+2*(lab.a+lab.b)+lab.S;
    assert(shift==54 && m0<16 && lab.a+lab.b>0);
    return word|(U(m0)<<54)|(U(lab.a+2*lab.b)<<58);
}

struct Canon {
    U first,second;
    vector<int> ways;
    void add(const Class &a,const T &b){
        if(a.canonical>first)return;
        for(int g:a.ways){
            U z=image(b,g);
            if(z<second){second=z;ways.clear();}
            if(z==second)ways.push_back(g);
        }
    }
    void push(const Lab& lab,const Point &p,const Masks &a,const Masks &b){
        T l,r;
        copy(a.begin(),a.end(),l.begin());
        copy(b.begin(),b.end(),r.begin());
        auto& c=classify(l);
        auto& d=classify(r);
        assert(l!=r);
        first=min(c.canonical,d.canonical);second=~U(0);
        ways.clear();
        add(c,r);add(d,l);
        int ix=classes.at(first).id,iy=classes.at(second).id;
        int aut=ways.size();
        assert(aut && 720%aut==0);
        U key=(U(ix)<<28)|(U(iy)<<10)|U(aut);
        for(int g:ways)items.emplace_back(key,payload(lab,p,raw[ix],raw[iy],g));
    }
};

long long collect(istream&file) {
    string line;
    Canon canonical;
    int records=0;
    long long total=0;
    items.reserve(10000000);
    while(getline(file,line)){
        if(line.empty())continue;
        istringstream in(line);
        int id,used,q;
        Z loose,exact;
        in>>id>>loose>>exact>>used;
        Point p{};
        for(int j=0;j<=R;j++)in>>p[j];
        assert(p[R]==1);
        Masks masks;
        while(in>>q)masks.push_back(q);
        assert(in.eof());
        const auto& lab=prof.at(id);
        assert(lab.w==1 && screen(lab,masks));
        Range at_point(p);
        assert(at_point.active()&&at_point.used==used&&at_point.rank(lab,masks));
        Counts all(lab,masks,used,false),c(lab,masks,used,true);
        assert(all.count()==loose&&c.count()==exact);
        Z count=0;
        for(auto [u,k]:c.dp[m])for(auto [v,h]:c.dp[m])if(u<=v&&(u|v)==c.all){
            for(const auto &a:c.expand(m,u))for(const auto &b:c.expand(m,v)){
                if(u==v&&a>b)continue;
                assert(a.size()==6&&b.size()==6);
                canonical.push(lab,p,a,b);
                count++;
            }
        }
        assert(count==exact);total+=count;records++;
    }
    assert(records==7416&&total==7520940);
    cerr<<"raw "<<records<<" "<<total<<" "<<items.size()<<"\n";
    sort(items.begin(),items.end());
    items.erase(unique(items.begin(),items.end()),items.end());
    cerr<<"unique "<<items.size()<<"\n";
    return total;
}

int slope_of(U v){return int(v>>54)&15;}
int marker(U v){return v>>58;}
int special(U v){return slope_of(v)-(marker(v)==3?4:2);}
D coords(U v){
    D d;for(int i=0;i<18;i++,v>>=3)d[i]=v&7;
    return d;
}
struct Weights{
    D d{};
    F f{};
    Weights operator+(const Weights& b)const{
        Weights out;
        for(int i=0;i<18;i++)out.d[i]=d[i]+b.d[i];
        for(int i=0;i<5;i++)out.f[i]=f[i]+b.f[i];
        return out;
    }
};
struct Frame{
    int masks[12];
    int used[12][28],size[12]{};
    Frame(U graph){
        for(int j=0;j<12;j++){
            int m=masks[j]=raw[j<6 ? graph>>28 : ((graph>>10)&262143)][j%6];
            for(int a=0;a<8;a++)if(m>>a&1)
              for(int b=a+1;b<8;b++)if(m>>b&1) used[j][size[j]++]=a*8+b;
        }
    }
    F faces(const D& ray)const{
        // Include the total bridge with order zero.
        int y[64]{};
        for(int j=0;j<12;j++)if(ray[j])
            for(int i=0;i<size[j];i++){
                auto &u=y[used[j][i]];
                u=max(u,ray[j]);
            }
        int t[8]{},Q=0;
        for(int j=2;j<8;j++){
            int q=t[j];
            for(int k=j+1;k<8;k++)q=max(q,y[j*8+k]-ray[k+10]);
            Q+=q;
            int p=ray[j+10]+q;
            int a[8];
            for(int i=0;i<8;i++)if(i<2||i>j){
                a[i]=i<2 ? y[8*i+j] : y[8*j+i];
                t[i]=max(t[i],t[j]+a[i]-p);
            }
            for(int i=0;i<8;i++)if(i<2||i>j)
                for(int k=i+1;k<8;k++)if(k<2||k>j)
                    y[8*i+k]=max(y[8*i+k],a[i]+a[k]-p);
        }
        return {-*min_element(ray.begin()+12,ray.end()),t[0],t[1],Q,Q+y[1]};
    }
};
using Mode=pair<int,int>;
using Bucket=array<int,4>;
struct Counts2{Z orbits=0,graphs=0;};
map<Bucket,Counts2> stats;
map<Bucket,vector<U>> examples;
map<array<int,5>,Counts2> common;
struct Family{int mask=0,dim=0,best=0;};
Z graphs=0,incidences=0,total_groups=0;


Row unit(int j){Row a{};a[j]=1;return a;}
Row operator+(const Row& a,const Row& b){
    Row c{};for(int j=0;j<20;j++)c[j]=a[j]+b[j];return c;
}
Row operator-(const Row& a,const Row& b){
    Row c{};for(int j=0;j<20;j++)c[j]=a[j]-b[j];return c;
}

struct CommonFace{
    // Coordinates: 12 proper lengths, 6 spectator powers, total length, w.
    Rank basis;
    int h[64]{},src[64]{},c[7]{};
    bool taken[64]{};
    struct Arc{int i,j,cost;};
    Arc edges[21];
    Row point{},sum_c{},energy{},dQ{};
    int index(int i,int j)const{
        assert(i!=j);
        return 8*min(i,j)+max(i,j);
    }
    int evalrow(const Row& u)const{
        return inner_product(u.begin(),u.begin()+20,point.begin(),0);
    }
    void tie(const Row& u){
        assert(evalrow(u)==0);basis.add(u,20);
    }
    Row dh(int i,int j){
        int k=index(i,j),bits=src[k];
        assert(bits);
        int first=__builtin_ctz(bits);
        Row main=unit(first);
        if(!taken[k]){
            taken[k]=true;
            for(bits&=bits-1;bits;bits&=bits-1)tie(unit(__builtin_ctz(bits))-main);
        }
        return main;
    }
    Row dcost(int k){
        auto [i,j,v]=edges[k];
        if(j==6)return unit(i+12);
        return unit(i+12)+unit(j+12)-dh(i+2,j+2);
    }
    // In a Kruskal tree any equal-cost fundamental exchange is active.
    int tree(int mask,Row *form=nullptr){
        if(__builtin_popcount(mask)<=1)return 0;
        int comp[7],path[7][7]{};
        iota(comp,comp+7,0);
        int total=0,count=0;
        for(int k=0;k<21;k++){
            auto [i,j,cost]=edges[k];
            if(!(mask>>i&1) || !(mask>>j&1))continue;
            int a=comp[i],b=comp[j];
            if(a!=b){
                total+=cost;count++;
                if(form){
                    for(int u=0;u<7;u++)if(comp[u]==a)
                        for(int v=0;v<7;v++)if(comp[v]==b)
                            path[u][v]=path[v][u]=path[u][i]|(1<<k)|path[j][v];
                    *form=*form+dcost(k);
                }
                for(int &u:comp)if(u==b)u=a;
            }else if(form){
                for(int joins=path[i][j];joins;joins&=joins-1){
                    int q=__builtin_ctz(joins);
                    if(edges[q].cost==cost)tie(dcost(q)-dcost(k));
                }
            }
        }
        assert(count+1==__builtin_popcount(mask));
        return total;
    }

    int mark(int a,int mask,bool global,Row *out=nullptr){
        int value=global?0:-10000;
        for(int i=0;i<6;i++)if(mask>>i&1)value=max(value,h[index(a,i+2)]-c[i]);
        if(out){
            bool fixed=global && !value;
            for(int i=0;i<6;i++)if((mask>>i&1) && h[index(a,i+2)]-c[i]==value){
                Row v=dh(a,i+2)-unit(12+i);
                if(fixed)tie(v-*out);
                else {*out=v;fixed=true;}
            }
            assert(fixed);
        }
        return value;
    }
    CommonFace(const Frame& graph,const Weights& wt){
        int length=0,eligible=0;
        int width=wt.f[4]-wt.f[3]-wt.f[1]-wt.f[2];
        assert(width>0);
        copy(wt.d.begin(),wt.d.end(),point.begin());point[19]=width;
        for(int i=0;i<6;i++){
            c[i]=point[12+i];
            if(!c[i])tie(unit(i+12));
            if(c[i]>=width)eligible|=1<<i;
            sum_c=sum_c+unit(i+12);
        }
        fill(src,src+64,1<<18);
        for(int j=0;j<12;j++)for(int u=0;u<graph.size[j];u++){
            int i=graph.used[j][u];
            if(h[i]<point[j]){src[i]=0;h[i]=point[j];}
            if(h[i]==point[j])src[i]|=1<<j;
        }
        for(int i=0;i<6;i++){
            edges[length++]={i,6,c[i]};
            for(int j=i+1;j<6;j++)
                edges[length++]={i,j,c[i]+c[j]-h[index(i+2,j+2)]};
        }
        assert(length==21);
        sort(edges,edges+21,[](const Arc& x,const Arc& y){return x.cost<y.cost;});
        Row full{},pa{},pb{};
        int D0=tree(127,&full);
        dQ=sum_c-full;
        int a=mark(0,63,true,&pa),b=mark(1,63,true,&pb);
        energy=pa+pb;
        assert(evalrow(full)==D0 && evalrow(dQ)==wt.f[3]);
        assert(a==wt.f[1] && b==wt.f[2] && evalrow(energy)==a+b);
        int mixed=0;
        if(h[1]==a+b+width){
            tie(dh(0,1)-energy-unit(19));
            mixed++;
        }
        for(int k=eligible;k;k=(k-1)&eligible){
            int d=tree(k)+tree(127^k);
            int p=mark(0,k,false),q=mark(1,k,false);
            assert(D0-d+p+q<=a+b+width);
            if(D0-d+p+q!=a+b+width)continue;
            Row separate{},p1{},p2{};
            tree(k,&separate);tree(127^k,&separate);
            mark(0,k,false,&p1);mark(1,k,false,&p2);
            tie(full-separate+p1+p2-energy-unit(19));
            mixed++;
        }
        assert(mixed && basis.rank<=18);
    }
    bool raised(const Row& x)const{
        assert(evalrow(x)==0);
        auto r=basis;r.add(x,20);return r.rank>basis.rank;
    }
    int test(int m,bool special)const{
        Row score=sum_c+dQ;
        if(!special)score=score+energy+energy;
        score[19]-=m-1;
        if(raised(score))return 4;
        if(raised(unit(18)))return 5;
        return 6;
    }
};

#include "multiplicity8_tangent.hpp"
map<array<int,6>,Counts2> sep_stats;
map<array<int,6>,vector<U>> sep_examples;
void compare_pairs(const Frame& frame,const vector<Weights>& base,size_t start,int full){
    auto project=[&](int i){
        array<int,14> v{};
        copy_n(base[i].d.begin(),12,v.begin());
        v[12]=base[i].f[1];v[13]=base[i].f[2];
        return v;
    };
    for(int u=0;u<int(base.size());u++)for(int v=0;v<u;v++){
        U a=items[start+u].second,b=items[start+v].second;
        bool same=slope_of(a)==slope_of(b),line=special(a)==special(b);
        if(!same&&!line)continue;
        if(same){
            auto x=project(u),y=project(v);
            assert(x!=y);
            int k=0;
            while(x[k]==y[k])++k;
            for(int t=0;t<v;t++)if(slope_of(items[start+t].second)==slope_of(a)){
                auto z=project(t);
                bool independent=false;
                for(int p=0;p<14;p++)if((z[p]-x[p])*(y[k]-x[k])!=(z[k]-x[k])*(y[p]-x[p]))
                    independent=true;
                assert(independent);
            }
            axis8::pair_test(slope_of(a),frame,base[u],base[v],full);
        }
        auto req=base[u]+base[v];
        auto f=frame.faces(req.d);
        int pre=0;
        if(f[0]==req.f[0]&&f[3]==req.f[3]){
            bool left=f[1]==req.f[1]&&f[2]==req.f[2],right=f[4]==req.f[4];
            pre=left?(right?4:1):(right?2:3);
        }
        auto save=[&](int mode,int m,int code,int rank){
            int i=marker(a),j=marker(b);
            array<int,6> key={mode,m,code,rank,min(i,j),max(i,j)};
            auto &hit=sep_stats[key];
            hit.orbits++;hit.graphs+=full;
            if(!sep_examples.count(key)){
                vector<U> data;
                for(int x:frame.masks)data.push_back(x);
                data.push_back(a);data.push_back(b);
                sep_examples[key]=data;
            }
        };
        if(pre!=4){
            if(same)save(1,slope_of(a),pre,-1);
            if(line)save(2,special(a),pre,-1);
        }else{
            CommonFace face(frame,req);
            if(same)save(1,slope_of(a),face.test(slope_of(a),false),face.basis.rank);
            if(line)save(2,special(a),face.test(special(a),true),face.basis.rank);
        }
    }
}
void inspect(size_t j,size_t k){
    U graph=items[j].first;
    Frame frame(graph);
    int aut=graph&1023,full=720/aut;
    int n=int(k-j);
    assert(n>=1 && n<=18);
    graphs+=full;incidences+=full*n;total_groups++;
    vector<Weights> base;
    map<Mode,Family> groups;
    for(int i=0;i<n;i++){
        U code=items[j+i].second;
        auto ray=coords(code);
        auto f=frame.faces(ray);
        auto [R,a,b,Q,W]=f;
        assert(R==0 && a+2*b==marker(code) && W==Q+a+b+1);
        assert(1+2*(a+b)+Q+accumulate(ray.begin()+12,ray.begin()+18,0)==slope_of(code));
        base.push_back({ray,f});
        groups[{0,0}].mask|=1<<i;
        groups[{1,slope_of(code)}].mask|=1<<i;
        groups[{2,special(code)}].mask|=1<<i;
        groups[{3,int(code>>54)}].mask|=1<<i;
    }
    compare_pairs(frame,base,j,full);
    vector<Weights> sums(1<<n);
    vector<bool> ok(1<<n);ok[0]=true;
    for(int mask=1;mask<(1<<n);mask++){
        int prev=mask&(mask-1),idx=__builtin_ctz(mask);
        if(!ok[prev])continue;
        auto &s=sums[mask];
        s=sums[prev]+base[idx];
        if(prev && frame.faces(s.d)!=s.f)continue;
        ok[mask]=true;
        int d=__builtin_popcount(mask);
        for(auto &[mode,cf]:groups)if((mask&cf.mask)==mask){
            if(d>cf.dim){cf.dim=d;cf.best=mask;}
            if(d>=2){
                auto &hit=common[{mode.first,mode.second,d,s.f[1],s.f[2]}];
                hit.orbits++;hit.graphs+=full;
            }
        }
    }
    for(auto [mode,cf]:groups){
        Bucket b{mode.first,mode.second,__builtin_popcount(cf.mask),cf.dim};
        auto &stat=stats[b];stat.orbits++;stat.graphs+=full;
        if(!examples.count(b)){
            vector<U> v{U(aut)};
            for(int mask:frame.masks)v.push_back(mask);
            int support=0,l=0;
            for(int p=0;p<n;p++)if(cf.mask>>p&1){
                if(cf.best>>p&1)support|=1<<l;
                l++;v.push_back(items[j+p].second);
            }
            v.push_back(support);
            examples[b]=v;
        }
    }
}

int main(int argc,char**argv){
    ios::sync_with_stdio(false);cin.tie(nullptr);
    assert(argc==2);init();setup();
    ifstream f(argv[1]);assert(f.good());
    collect(f);
    axis8::enumerate();
    for(size_t j=0,k;j<items.size();j=k){
        k=j+1;
        while(k<items.size() && items[k].first==items[j].first)k++;
        inspect(j,k);
    }
    cout<<"S "<<items.size()<<" "<<total_groups<<" "<<graphs<<" "<<incidences<<"\n";
    axis8::report();
    for(auto &[p,v]:stats){
        cout<<"H";for(int q:p)cout<<" "<<q;
        cout<<" "<<v.orbits<<" "<<v.graphs<<"\n";
    }
    for(auto &[p,v]:common){
        cout<<"C";for(int q:p)cout<<" "<<q;
        cout<<" "<<v.orbits<<" "<<v.graphs<<"\n";
    }
    for(auto &[p,v]:sep_stats){
        cout<<"P";for(int q:p)cout<<" "<<q;
        cout<<" "<<v.orbits<<" "<<v.graphs<<"\n";
        cout<<"V";for(int q:p)cout<<" "<<q;
        for(auto x:sep_examples[p])cout<<" "<<x;
        cout<<"\n";
    }
    for(auto &[p,v]:examples){
        cout<<"E";for(int q:p)cout<<" "<<q;
        for(U q:v)cout<<" "<<q;
        cout<<"\n";
    }
    return 0;
}
