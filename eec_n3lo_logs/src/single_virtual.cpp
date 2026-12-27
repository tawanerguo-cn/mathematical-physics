// Compare two cuts of a labelled graph with two oriented measured edges.
// No numerical linear algebra and no new search over virtual orders.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>
using namespace std;
using Byte = unsigned char;
using Perm = array<Byte,14>;
using Key = array<Byte,22>;
using Vec = vector<int>;
struct Hash {
    template<size_t N> size_t operator()(const array<Byte,N> &k) const {
        size_t h=0;
        for(int x:k) h=h*257+x;
        return h;
    }
};
struct Profile {
    int n, id, base, E[8], lam[8][8], c[8]{}, d[256];
    vector<array<Byte,256>> aut;
    void read(istream& s){
        s>>id>>base;
        for(int i=0;i<n;i++) s>>E[i];
        for(int i=0;i<n;i++) for(int j=0;j<n;j++) s>>lam[i][j];
        if(n==8) for(int i=2;i<8;i++) s>>c[i];
        for(int m=0;m<(1<<n);m++){
            d[m]=100;
            for(int i=0;i<n;i++) if(m>>i&1) for(int j=0;j<i;j++) if(m>>j&1)
                d[m]=min(d[m],E[i]+E[j]+lam[i][j]);
        }
        assert(d[(1<<n)-1]==0);
        int p[]={0,1,2,3,4,5,6,7};
        do {
            bool ok=true;
            for(int i=0;i<n;i++){
                ok&=E[i]==E[p[i]];
                for(int j=0;j<i;j++) ok&=lam[i][j]==lam[p[i]][p[j]];
            }
            if(ok){
                array<Byte,256> t{};
                for(int i=1;i<(1<<n);i++){
                    int j=__builtin_ctz(i);
                    t[i]=t[i-(1<<j)]|(1<<p[j]);
                }
                aut.push_back(t);
            }
        }while(next_permutation(p+2,p+n));
    }
};
struct Arm {
    Vec b,g,d;
    void read(istream& f){
        int k; f>>k; assert(k==1||k==3);
        for(Vec* v:{&b,&g,&d}){
            int n; f>>n; v->resize(n);
            for(int& x:*v) f>>x;
            if(--k==0) break;
        }
    }
};
struct Graph {
    int nv=2, ne=0, left=1, ends[2][8]{}, degree[14]{}, adj[14][3]{};
    int u[18],v[18],d[18],slot[18],hard[18]{},turn[18]{};
    int spec[8]{};
    void edge(int a,int b,int w,int h,int tag=0,int isloop=0) {
        assert(a!=b && w>=0 && w<8 && ne<18);
        u[ne]=a; v[ne]=b; d[ne]=w; hard[ne]=h; slot[ne]=tag;turn[ne]=isloop;ne++;
    }
    void join(int a,int b){
        assert(a!=b && degree[a]<3 && degree[b]<3);
        adj[a][degree[a]++]=b; adj[b][degree[b]++]=a;
    }
    void arm(int side, const Arm& a, const Profile& p){
        int begin=nv, mask=0,at[256];
        int stiff=0;
        for(int j=0;j<p.n;j++) if(!p.E[j]) stiff|=1<<j;
        for(int m:a.g) mask|=m;
        const int all=(1<<p.n)-1;
        at[all]=side;
        for(int m:a.b) at[m]=nv++;
        int loop=nv;
        nv+=a.g.size();
        auto parent=[&](int m){
            if(mask && m!=mask && (mask&m)==m){
                for(int q:a.b) if(q!=m && q!=mask && (q&mask)==q && (q&m)==m)
                    return at[q];
                for(int i=0;i<int(a.g.size());i++)
                    if((a.g[i]&m)==m) return loop+i;
                assert(false);
            }
            for(int q:a.b) if(q!=m && (q&m)==m) return at[q];
            return side;
        };
        auto lift=[&](int m,int w){
            // [R_i] = c_i + max(0, [G_ij]-c_j), including j=i.
            int low=100;
            for(int j=2;j<p.n;j++) if(m>>j&1) low=min(low,p.c[j]);
            for(int i=2;i<p.n;i++) if(m>>i&1) spec[i]=max(spec[i],p.c[i]+w-low);
        };
        for(int m:a.b) {
            edge(parent(m),at[m],p.d[m],m&stiff);
            lift(m,p.d[m]);
        }
        if(mask){
            int M=*max_element(a.d.begin(),a.d.end());
            assert(a.d.size()==a.g.size()+1);
            int k=a.d.size(), sums[9]{};
            for(int i=1;i<k;i++) sums[i]=sums[i-1]|a.g[i-1];
            for(int i=0;i<k;i++) {
                int h=0;
                for(int j=0;j<k;j++) if(a.d[j]==M) h|=sums[i]^sums[j];
                edge(i?loop+i-1:at[mask],i+1<k?loop+i:at[mask],a.d[i],
                     M?h&stiff:256,0,1);
                int part=0;
                for(int j=i+1;j<k;j++){
                    part|=a.g[j-1];
                    lift(part,a.d[i]+a.d[j]-M);
                }
            }
        }
        for(int i=0;i<p.n;i++) ends[side][i]=parent(1<<i);
        if(side==0) for(int i=begin;i<nv;i++) left|=1<<i;
    }
    Graph(const Arm& x,const Arm& y,const Profile &p){
        for(int i=2;i<p.n;i++) spec[i]=p.c[i];
        arm(0,x,p); arm(1,y,p);
        for(int i=2;i<p.n;i++) edge(ends[0][i],ends[1][i],spec[i],p.E[i]?0:1<<i,i);
        assert(ne==18 && nv==14 && __builtin_popcount(left)==p.n-1);
        for(int i=0;i<18;i++) join(u[i],v[i]);
        for(int i=0;i<2;i++) join(ends[0][i],ends[1][i]);
        for(int i=0;i<14;i++) assert(degree[i]==3-(i<2));
    }
    static int paircode(int x,int y){return 16*min(x,y)+max(x,y);}
    Key canonical(vector<Perm>& maps) const {
        int color[14]{};
        color[0]=1; color[1]=2;
        for(int i=0;i<2;i++) for(int s=0;s<2;s++)
            color[ends[s][i]]|=1<<(2+2*i+s);
        Perm order{};
        for(int i=0;i<14;i++) order[i]=i;
        int old=0, sizes[15];
        for(;;){
            unsigned codes[14];
            for(int i=0;i<14;i++){
                int a=color[adj[i][0]]+1, b=color[adj[i][1]]+1;
                int c=degree[i]==3?color[adj[i][2]]+1:0;
                if(a>b) swap(a,b);
                if(b>c) swap(b,c);
                if(a>b) swap(a,b);
                codes[i]=((color[i]*128+a)*128+b)*128+c;
            }
            sort(order.begin(),order.end(),[&](int a,int b){
                return codes[a]!=codes[b]?codes[a]<codes[b]:a<b;
            });
            int k=0;
            for(int i=0;i<14;i++){
                if(!i||codes[order[i]]!=codes[order[i-1]]) sizes[k++]=i;
                color[order[i]]=k-1;
            }
            sizes[k]=14;
            if(k==old||k==14){old=k;break;}
            old=k;
        }
        Key best; best.fill(255); maps.clear();
        while(true){
            Perm f;
            for(int i=0;i<14;i++) f[order[i]]=i;
            Key a{};
            a[0]=f[0];a[1]=f[1];
            for(int i=0;i<2;i++) a[2+i]=16*f[ends[0][i]]+f[ends[1][i]];
            for(int i=0;i<18;i++) a[4+i]=paircode(f[u[i]],f[v[i]]);
            sort(a.begin()+4,a.end());
            if(a<best){best=a;maps.clear();}
            if(a==best) maps.push_back(f);
            int j=0;
            while(j<old && !next_permutation(order.begin()+sizes[j],order.begin()+sizes[j+1])) j++;
            if(j==old) break;
        }
        assert(!maps.empty());
        return best;
    }
};
struct Image {
    unsigned short left;
    Byte id;
    Perm f;
    array<Byte,18> d,s;
    int hard=0;
    Image(const Graph& g,const Perm &perm,int p,const Key &key)
        :left(0),id(p),f(perm){
        for(int i=0;i<14;i++) if(g.left>>i&1) left|=1<<f[i];
        d.fill(255);
        for(int i=0;i<18;i++){
            int a=Graph::paircode(f[g.u[i]],f[g.v[i]]);
            int j=lower_bound(key.begin()+4,key.end(),a)-key.begin()-4;
            while(j<18 && d[j]!=255) j++;
            assert(j<18 && key[4+j]==a);
            d[j]=g.d[i];
            s[j]=g.slot[i];
            hard|=(g.hard[i]>0)<<j;
        }
    }
};
struct Tree {
    array<Byte,6> x;
    void unpack(const Byte* src,int m){
        for(int i=0;i<5;i++){
            int a=src[i];
            x[i]=a | ((m!=a && (a&m)==m)?2:0);
        }
        x[5]=m==253?m:m|2;
        sort(x.begin(),x.end());
    }
    array<Byte,6> permute(const array<Byte,256>& table) const{
        auto y=x;
        for(auto &t:y) t=table[t];
        sort(y.begin(),y.end());
        return y;
    }
    Arm arm() const {return {Vec(x.begin(),x.end()),{}, {}};}
};
using Database = unordered_map<Key,vector<Image>,Hash>;
static Profile profiles[128];
static Database db;
static int selected;
static ofstream raw;
static void put(unsigned n,int size){
    for(int i=0;i<size;i++) {raw.put(n&255);n>>=8;}
    assert(!n);
}
static inline int hexval(char c){
    return c>='a'?10+c-'a':c-'0';
}
static void insert(const Graph& g,const Profile&p){
    vector<Perm> maps;
    auto key=g.canonical(maps);
    vector<Image>& list=db[key];
    for(auto &f:maps){
        Image o(g,f,p.id,key);
        size_t start=list.size();
        list.push_back(o);
        for(int i=1;i<18;i++) if(key[i+4]==key[i+3]){
            assert(i==1 || key[i+3]!=key[i+2]);
            assert(o.s[i] && o.s[i-1]);
            size_t end=list.size();
            for(size_t j=start;j<end;j++){
                Image t=list[j];
                swap(t.s[i],t.s[i-1]);
                swap(t.d[i],t.d[i-1]);
                if((t.hard>>i^t.hard>>(i-1))&1) t.hard^=3<<(i-1);
                list.push_back(t);
            }
        }
    }
}
static void eig(istream& fin,const Profile& p){
    int num,total,index=0, kept=0, cover=0;
    using Pair=array<Byte,12>;
    static auto pack=[](const auto&l,const auto&r){
        Pair pair;
        copy(l.begin(),l.end(),pair.begin());copy(r.begin(),r.end(),pair.begin()+6);
        return pair;
    };
    unordered_set<Pair,Hash> actual,expanded;
    fin>>num>>total;
    for(int a=0;a<num;a++){
        string code; fin>>code;
        if(selected && p.base!=selected) continue;
        vector<Byte> raw;
        for(int i=0;i<int(code.size());i+=2) raw.push_back(16*hexval(code[i])+hexval(code[i+1]));
        for(int i=10;i<int(raw.size());i+=3,index++){
            assert(raw[i+2]==0);
            Tree x,y;
            x.unpack(&raw[0],raw[i]);y.unpack(&raw[5],raw[i+1]);
            if(x.x>y.x) swap(x,y);
            auto pair=pack(x.x,y.x);
            assert(actual.insert(pair).second);
            int stab=0;
            bool take=true;
            vector<Pair> images;
            for(const auto& t:p.aut){
                auto l=x.permute(t),r=y.permute(t);
                if(l>r) swap(l,r);
                auto here=pack(l,r);
                if(here<pair){take=false;break;}
                stab+=(here==pair);
                images.push_back(here);
            }
            if(!take) continue;
            expanded.insert(images.begin(),images.end());
            assert(stab>0);
            cover+=int(p.aut.size())/stab; kept++;
            Arm l=x.arm(),r=y.arm();
            insert(Graph(l,r,p),p);
            insert(Graph(r,l,p),p);
        }
    }
    if(!selected || p.base==selected) {
        assert(cover==total && index==total && actual==expanded);
        cerr<<"8 "<<p.id<<" "<<index<<" "<<kept<<" "<<db.size()<<endl;
    }
}
using Tuple = vector<int>;
static map<Tuple,long long> counts;
static void add(initializer_list<int> args){counts[Tuple(args)]++;}
static int assign(const Profile &p,const Image&a,const Image&b,const Graph&g,const Key&key){
    // The 6 new unmeasured cuts are ordered by their original edge numbers.
    array<int,6> image{};
    int n=0;
    bool used[18]{};
    for(int i=0;i<18;i++){
        int t=Graph::paircode(a.f[g.u[i]],a.f[g.v[i]]);
        int j=lower_bound(key.begin()+4,key.end(),t)-key.begin()-4;
        while(j<18 && used[j])j++;
        assert(j<18 && key[4+j]==t);
        used[j]=true;
        assert(a.d[j]==g.d[i] && a.s[j]==g.slot[i]);
        if(b.s[j]) image[n++]=b.s[j];
    }
    assert(n==6);
    int best=720;
    for(const auto& perm:p.aut){
        int code=0,remain=252;
        for(int t:image){
            int bit=perm[1<<t];
            assert((bit&remain)==bit);
            code=code*__builtin_popcount(remain)+__builtin_popcount(remain&(bit-1));
            remain^=bit;
        }
        assert(!remain);
        best=min(best,code);
    }
    return best;
}
using Weighted=array<Byte,40>;
struct Labels {
    unsigned int tags=0, target=0, flag=0;
    int freq=0;
};
static unordered_map<Weighted,Labels,Hash> labels;
static int group(int id,int top){
    assert(id>=1&&id<=8);
    return id==6?6+top:id==8?10:id;
}
static int code8(int p){return p==15?0:p==35?1:p==36?2:p==40?3:p==41?4:5;}
static int tree_count(const Key& key){
    static unordered_map<Key,int,Hash> cache;
    auto [it,isnew]=cache.emplace(key,0);
    if(!isnew)return it->second;
    int left=1<<key[0],right=1<<key[1],adj[14]{};
    for(int i=2;i<22;i++){
        int v=key[i]/16,w=key[i]%16;
        if(i<4){left|=1<<v;right|=1<<w;}
        adj[v]|=1<<w;adj[w]|=1<<v;
    }
    const int all=(1<<14)-1;
    auto connected=[&](int start,int side){
        int visited=start, queue=start;
        while(queue){
            int v=__builtin_ctz(queue);
            queue&=queue-1;
            int add=adj[v]&side&~visited;
            visited|=add;queue|=add;
        }
        return visited==side;
    };
    int free=all^(left|right),number=0;
    for(int part=free;part;part=(part-1)&free){
        int set=part|left;
        if(__builtin_popcount(set)!=7)continue;
        if(!connected(1<<key[0],set)||!connected(1<<key[1],all^set))continue;
        int cut=0;
        for(int i=2;i<22;i++)cut+=((set>>(key[i]>>4))^(set>>(key[i]&15)))&1;
        number+=cut==8;
    }
    it->second=number;
    return number;
}
static int compare(const Graph& g,const Profile& p,int ordinal,int top){
    vector<Perm> maps;
    auto key=g.canonical(maps);
    Image a(g,maps[0],p.id,key);
    auto it=db.find(key);
    int ok=0,tags=0,dist=99,weak=99,close=99;
    set<int> cuts;
    set<unsigned> strong;
    set<int> shifts;
    int shortdist=99;
    int any=0;
    if(it!=db.end()) for(const auto& b:it->second){
        const auto& q=profiles[b.id];
        bool vrt=true, same=true,energy=true,orient=true,hardorient=true;
        int cross[8]={0,1};
        for(int j=0;j<18;j++){
            if(a.d[j]!=b.d[j]){
                same=false;
                if(!a.s[j] && !b.s[j]) vrt=false;
            }
            if(a.s[j] && b.s[j]){
                int i=a.s[j], k=b.s[j];
                cross[i]=k;
                energy&=p.E[i]==q.E[k] && p.c[i]==q.c[k];
                orient&=!((a.left^b.left)>>(key[4+j]/16)&1);
                if(!p.E[i]) hardorient&=!((a.left^b.left)>>(key[4+j]/16)&1);
            }
        }
        for(int i=2;i<7;i++) if(cross[i]) for(int j=0;j<i;j++) if(j<2||cross[j])
            energy&=p.lam[i][j]==q.lam[cross[i]][cross[j]];
        int r=__builtin_popcount(a.left^b.left);
        if(q.base!=p.base+top){
            assert(!selected);
            any|=1|(vrt?2:0)|(same?4:0)|(vrt&&energy?8:0)|(same&&energy?16:0);
            continue;
        }
        ok|=1|(vrt?2:0)|(same?4:0)|(vrt&&energy?8:0)|(same&&energy?16:0)
               |(same&&energy&&orient?32:0);
        if(same&&energy&&a.hard==b.hard) ok|=64|(hardorient?128:0)|(orient?256:0);
        if(same&&energy&&a.hard==b.hard&&hardorient){
            int to=0;
            for(int i=0;i<14;i++) if(b.left>>a.f[i]&1) to|=1<<i;
            assert((to&3)==1 && __builtin_popcount(to)==7);
            int value=assign(q,a,b,g,key);
            assert(value<720);
            unsigned packed=(unsigned(!orient)<<31)|(unsigned(b.id)<<24)|(to<<10)|value;
            strong.insert(packed);
            shifts.insert(to);
            shortdist=min(shortdist,r);
        }
        close=min(close,r);
        if(vrt&&energy) weak=min(weak,r);
        if(same&&energy){
            tags|=1<<code8(b.id);
            dist=min(dist,r);
            cuts.insert(b.left);
        }
    }
    add({0,p.id,top,ok,tags});
    if(!selected)add({14,p.id,top,ok,any});
    int possible=tree_count(key);
    assert(possible>=int(shifts.size()) && (possible||(!ok&&!any)));
    add({17,p.id,top,ok&15,possible});
    add({1,p.id,top,close,weak,dist,int(cuts.size())});
    if(dist==99) add({2,p.id,top,ok,int(maps.size())});
    assert(strong.empty()==(dist==99) && shifts.size()==strong.size());
    assert(__builtin_popcount(tags)<=1 && dist==shortdist);
    add({8,p.id,top,shortdist,int(shifts.size()),int(strong.size())});
    put(p.id,1);put(ordinal,3);
    put((ok&15)+16*int(strong.size()),1);
    for(auto z:strong)put(z,4);
    Weighted sig;
    copy(key.begin(),key.end(),sig.begin());
    fill(sig.begin()+22,sig.end(),255);
    for(auto& f:maps){
        auto d=Image(g,f,p.id,key).d;
        for(int i=1;i<18;i++) if(key[i+3]==key[i+4] && d[i-1]>d[i]) swap(d[i-1],d[i]);
        if(lexicographical_compare(d.begin(),d.end(),sig.begin()+22,sig.end()))
            copy(d.begin(),d.end(),sig.begin()+22);
    }
    auto& state=labels[sig];
    state.tags|=1u<<group(p.id,top);
    state.target|=tags;
    state.flag|=1u<<(strong.empty()?0:1);
    state.freq++;
    return ok;
}
static set<pair<Vec,Vec>> fifth;
static int contraction(const Profile& p,const Arm& a,const Vec& tree,int top,int ok,int shape){
    if(p.id!=6)return 0;
    int flags=0,n=0;
    for(int i=0;i<int(a.d.size());i++){
        Vec masks=a.b;
        bool same=true,twice=true;
        for(int j=0;j<int(a.d.size());j++) if(i!=j){
            int part=0;
            for(int k=min(i,j);k<max(i,j);k++) part|=a.g[k];
            if(__builtin_popcount(part)==1||part==127)continue;
            if(find(a.b.begin(),a.b.end(),part)==a.b.end()){
                masks.push_back(part);
                same&=a.d[j]==p.d[part];
            }else twice&=a.d[j]==p.d[part];
        }
        sort(masks.begin(),masks.end());
        assert(masks.size()==5);
        if(!fifth.count(minmax(masks,tree)))continue;
        n++;
        flags|=1|(same?2:0)|(same&&a.d[i]==top?4:0)|(same&&twice&&a.d[i]==top?8:0);
    }
    add({10,p.id,top,int(ok>=16),shape,flags,n});
    return flags;
}
static void record_detail(const Profile&p,const Arm& a,int ok,int top,const Graph&gr,const Vec&tree){
    int l=find(a.d.begin(),a.d.end(),top)-a.d.begin();
    int r=int(a.d.size())-1-(find(a.d.rbegin(),a.d.rend(),top)-a.d.rbegin());
    int all=0,peak=0,digits=0;
    for(int i=0;i<int(a.g.size());i++){
        all|=a.g[i]; if(l<=i&&i<r) peak|=a.g[i];
    }
    for(int d:a.d)digits=10*digits+1+d;
    auto role=[&](int m){
        int code=(m&1)*10000+(m>>1&1)*1000;
        for(int j=2;j<7;j++) if(m>>j&1)
            code+=p.E[j]?(p.lam[0][j]?100000:1):(p.lam[0][j]?100:10);
        return code;
    };
    add({3,p.id,top,int(ok>=16),role(peak)});
    add({4,p.id,top,int(ok>=16),role(peak),role(all)});
    add({5,p.id,top,int(ok>=16),role(peak),digits,l,r});
    int seen[14]{},hard[14]{},label[14]{},soft[14][3],degree[14]{};
    auto link=[&](int u,int v,int h){
        if(h) {
            hard[u]++;hard[v]++;
            label[u]|=h;label[v]|=h;
        } else {
            soft[u][degree[u]++]=v;
            soft[v][degree[v]++]=u;
        }
    };
    for(int i=0;i<18;i++) link(gr.u[i],gr.v[i],gr.hard[i]);
    link(gr.ends[0][0],gr.ends[1][0],1);
    int code=0;
    int recoil=0,blocked=0, touched=0, unary[7]{}, zero=0, arms[2]{},single=0;
    bool mark_on_I=false;
    for(int j=2;j<p.n;j++) if(!p.E[j] && !p.lam[0][j])recoil|=1<<j;
    if(top==1)blocked|=recoil&peak;
    for(int i=0;i<18;i++) if(gr.d[i]>0&&__builtin_popcount(gr.hard[i])>=2) blocked|=gr.hard[i];
    for(int s=0;s<2;s++){
        int mask=label[gr.ends[s][1]];
        if(__builtin_popcount(mask)==1) blocked|=mask;
    }
    for(int i=0;i<14;i++) if(degree[i]&&!seen[i]){
        int n=1,edges=0,leaves=0,q[14]={i};
        seen[i]=1;
        for(int j=0;j<n;j++){
            int a=q[j];
            if(hard[a]) {assert(hard[a]==2-(a<2) && degree[a]==1); leaves++;}
            edges+=degree[a];
            for(int k=0;k<degree[a];k++){
                int b=soft[a][k];
                if(!seen[b]) {seen[b]=1;q[n++]=b;}
            }
        }
        int cyc=1+edges/2-n;
        assert(cyc==0||cyc==1);
        int part=10*cyc+leaves;
        int count[14]{};
        for(int j=0;j<n;j++) if(hard[q[j]]){
            int v=q[j];
            if(cyc){
                int prev=v,at=soft[v][0];
                for(int z=0;degree[at]==2;z++){
                    int next=soft[at][0]^soft[at][1]^prev;
                    prev=at;at=next;assert(z<14);
                }
                assert(degree[at]==3);
                count[at]++;
            }
            if(part==2){
                touched|=label[v];assert(single<2);
                arms[single++]=label[v];continue;
            }
            if(__builtin_popcount(label[v])==1 && (recoil&label[v]))
                unary[__builtin_ctz(label[v])]++;
            if((label[v]&256) || (__builtin_popcount(label[v])>=2 && p.d[label[v]]==0))zero++;
        }
        if(part==13){
            int attachments=*max_element(count,count+14);
            assert(attachments==1||attachments==2);
            if(attachments==2)part=23;
        }
        if(part==2) for(int s=0;s<2;s++) for(int j=0;j<n;j++)
            if(q[j]==gr.ends[s][1]) mark_on_I=true;
        if(!code) code=part;
        else code=100*min(code,part)+max(code,part);
    }
    int near=0,remote=0;
    for(int s=0;s<2;s++){
        int v=gr.ends[s][1];
        int kind=hard[v]==0?1:(label[v]&recoil)?3:2;
        if(s)remote=kind;else near=kind;
    }
    add({6,p.id,top,int(ok>=16),code});
    add({7,p.id,top,int(ok>=16),code,near,remote});
    int choice=99;
    for(int i=2;i<7;i++) if(unary[i] && !((touched|blocked)>>i&1)
                && unary[i]<=(code==4?2:1)) choice=min(choice,unary[i]);
    add({11,p.id,top,int(ok>=16),code,choice,zero});
    if(code==203&&top==2&&p.id==6&&choice==99){
        int sharing=0;
        for(int t=0;t<2;t++){
            int bit=arms[t],other=arms[1-t];
            if(__builtin_popcount(bit)!=1||!(bit&recoil)||(bit&blocked)) continue;
            if(unary[__builtin_ctz(bit)]!=1 || bit==other) continue;
            if(p.d[bit|other]==0) sharing=1;
        }
        add({15,p.id,top,int(ok>=16),code,sharing,int(mark_on_I),near,remote});
    }
    int peaktype=(p.id==6&&top==1)?((peak&recoil)?1:((peak&1)?2:3)):0;
    add({12,p.id,top,int(ok>=16),code,peaktype,near,remote,r-l});
    if(p.id==5||top==3){
        // Delete the extra tight soft line(s) and trim pure-soft stubs.
        bool keep[18]{};
        int deg[14]{},nodes=0,edges=0,terminal=0,eligible=0;
        for(int i=0;i<18;i++) if(!gr.hard[i]){
            if(p.id==5 ? gr.slot[i]==6 : gr.turn[i] && gr.d[i]==3) continue;
            keep[i]=true;
            deg[gr.u[i]]++;deg[gr.v[i]]++;
        }
        for(;;){
            bool changed=false;
            for(int i=0;i<18;i++) if(keep[i]){
                int x=gr.u[i],y=gr.v[i];
                if((!hard[x]&&deg[x]==1)||(!hard[y]&&deg[y]==1)){
                    deg[x]--;deg[y]--;keep[i]=false;changed=true;
                }
            }
            if(!changed)break;
        }
        for(int v=0;v<14;v++){
            if(deg[v]){
                nodes++;edges+=deg[v];
                if(hard[v]){
                    terminal++;
                    if(__builtin_popcount(label[v])==1)eligible|=label[v]&recoil;
                }
            }else if(degree[v]&&hard[v]&&__builtin_popcount(label[v])==1) blocked|=label[v];
        }
        choice=(eligible&~blocked)?1:99;
        assert(terminal==3 && 1+edges/2-nodes==0);
        add({13,p.id,top,int(ok>=16),code,terminal,1+edges/2-nodes,choice});
    }
    if(choice==99)add({16,p.id,top,int(ok>=16),code,peaktype,near,remote});
    assert(zero<4);
    int flags=contraction(p,a,tree,top,ok,code);
    put(code,1);
    put((choice==99?0:choice)+4*zero+16*flags,1);
}
static void seven(istream &fin,Profile& p){
    int na,ns,nh,total; fin>>na>>ns>>nh>>total;
    vector<Arm> arms(na);
    for(auto& a:arms) a.read(fin);
    vector<Vec> sets(ns);
    for(auto& v:sets){int n;fin>>n;v.resize(n);for(auto& i:v)fin>>i;}
    int ordinal=0,used=0;
    for(int i=0;i<nh;i++){
        int l,r,top,q;
        fin>>l>>r>>top;
        for(int j=2;j<7;j++) fin>>p.c[j];
        fin>>q;assert(q==1);
        if(p.id==9 || p.id==10 || p.id==46 || (selected && p.base+top!=selected)){
            ordinal+=sets[l].size()*sets[r].size();continue;
        }
        for(int x:sets[l]) for(int y:sets[r]){
            Graph g(arms[x],arms[y],p);
            auto ok=compare(g,p,ordinal,top);
            record_detail(p,arms[y],ok,top,g,arms[x].b);
            used++;ordinal++;
        }
    }
    assert(ordinal==total);
    if(used) cerr<<"7 "<<p.id<<" "<<used<<endl;
}
int main(int argc,char**argv){
    ios::sync_with_stdio(false); cin.tie(nullptr);
    assert(argc==4);
    selected=stoi(argv[1]); ifstream fin(argv[2]);ofstream out(argv[3]);
    raw.open(string(argv[3])+".bin",ios::binary);
    int n;
    fin>>n;assert(n==6750);
    while(n--){
        Vec l(5),r(5);
        for(int& i:l)fin>>i;
        for(int& i:r)fin>>i;
        fifth.insert(minmax(l,r));
    }
    assert(fifth.size()==6750);
    while(fin>>n){
        Profile p{};p.n=n;p.read(fin);
        if(n==8){
            profiles[p.id]=p;
            eig(fin,p);
        }else{assert(n==7);seven(fin,p);}
    }
    raw.close();
    assert(fin.eof() && out.good() && raw.good());
    for(auto& it:labels){
        auto& a=it.second;
        add({9,int(a.tags),int(a.target),int(a.flag),a.freq});
    }
    for(auto& [ks,c]:counts){
        for(int q:ks) out<<q<<" ";
        out<<c<<"\n";
    }
}
