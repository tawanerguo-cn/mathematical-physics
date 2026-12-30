// Physical recuts of the slope-eleven Y graph. Reuse the original
// reconstruction of the arms from sections 64 and 70.
#if defined(__GNUC__)
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wreturn-type"
#endif
#define main old_seven_main
#include "single_virtual.cpp"
#undef main
#if defined(__GNUC__)
#pragma GCC diagnostic pop
#endif
#include <tuple>
#include <cstdlib>
#include <numeric>
namespace m11 {
static int family,ordinal;
struct Edge {int a,b,d,h; char tag;};
struct Full {
    Edge e[20]{};
    int n=0, left=0, r[2]{},ht[2][8][8]{};
    static int role(char x) {return int(string("shABjxyk").find(x));}
    void see(int s,int mask,int height,const string& ord){
        if(height<=0) return;
        int roles[8],m=0;
        for(;mask;mask&=mask-1) roles[m++]=role(ord[__builtin_ctz(mask)]);
        for(int i=0;i<m;i++) for(int j=0;j<m;j++){
            auto &h=ht[s][roles[i]][roles[j]];h=max(h,height);
        }
    }
    void put(int a,int b,int d,int h,char t=0){
        assert(a!=b && n<20 && min(a,b)>=0 && max(a,b)<14);
        e[n++]={a,b,d,h,t};
    }
    void fail(int line) const {
        cerr<<"error: "<<line<<" source "<<family<<" "<<ordinal<<" roots "<<r[0]<<","<<r[1]<<" mask "<<left<<"\n";
        for(auto [a,b,d,h,t]:e) cerr<<a<<" "<<b<<" d"<<d<<" H"<<h<<" "<<(t?t:'-')<<"\n";
        abort();
    }
};
#define REQUIRE(x) do{if(!(x)) g.fail(__LINE__);}while(0)
static int wt(char t){return t=='h'?1:t=='j'?2:t=='A'?4:t=='B'?8:0;}
static int share(char t){return t=='k'?2:t=='x'||t=='y'||t=='j';}
static Full convert(const Arm& a,const Arm& b,const Profile& p,const string& ord){
    Graph x(a,b,p);
    Full g;
    g.r[0]=0;g.r[1]=1;g.left=x.left;
    for(int s=0;s<2;s++){
        const auto &arm=s?b:a;
        for(int m:arm.b) g.see(s,m,p.d[m],ord);
        if(!arm.g.empty()){
            int top=*max_element(arm.d.begin(),arm.d.end());
            for(int i=0;i<int(arm.d.size());i++){
                int z=0;
                for(int j=i+1;j<int(arm.d.size());j++){
                    z|=arm.g[j-1];g.see(s,z,arm.d[i]+arm.d[j]-top,ord);
                }
            }
        }
    }
    for(int j=0;j<18;j++){
        assert(x.hard[j]<256);
        int H=0;
        for(int k=0;k<int(ord.size());k++) if(x.hard[j]>>k&1) H|=wt(ord[k]);
        g.put(x.u[j],x.v[j],x.d[j],H,x.slot[j]?ord[x.slot[j]]:0);
    }
    for(int i=0;i<2;i++) g.put(x.ends[0][i],x.ends[1][i],-1,wt(ord[i]),ord[i]);
    return g;
}
// Enumerate virtual spanning trees by complementary masks. Each rooted
// tree deletion contributes the separated real terminals to the two-forest.
struct Side {
    int v,m,root,at[8],u[14],w[14],d[14],hard[14]{};
    int read(istream& f,const string& ord,int off,Full& g,int *spec){
        int k=ord.size();
        f>>root;
        for(int i=0;i<k;i++) f>>at[i];
        f>>m;v=root+1;
        for(int i=0;i<m;i++){f>>u[i]>>w[i]>>d[i];v=max(v,max(u[i],w[i])+1);}
        for(int i=0;i<k;i++) v=max(v,at[i]+1);
        int rank=m-v+1;
        assert(rank>=0 && rank<=3 && off+v<=14);
        int best=-1, forest[256];
        fill(forest,forest+256,-100);
        auto tree=[&](int rem){
            int path[14]{},seen=1<<root,val=0,free=((1<<m)-1)^rem;
            for(int j=rem;j;j&=j-1) val+=d[__builtin_ctz(j)];
            for(int z=0;z<v-1;z++){
                int i,a=0,b=0;
                for(i=0;i<m;i++) if(free>>i&1){
                    a=u[i];b=w[i];if(((seen>>a)^(seen>>b))&1) break;
                }
                if(i==m) return;
                if(seen>>b&1) swap(a,b);
                path[b]=path[a]|(1<<i);
                seen|=1<<b;free^=1<<i;
            }
            int below[14]{};
            for(int i=0;i<k;i++)
                for(int x=path[at[i]];x;x&=x-1) below[__builtin_ctz(x)]|=1<<i;
            if(val>best) {best=val;fill(hard,hard+m,0);}
            for(int i=0;i<m;i++) if(!(rem>>i&1)){
                int mask=below[i];
                forest[mask]=max(forest[mask],val+d[i]);
                if(val==best) for(int j=0;j<k;j++) if(mask>>j&1) hard[i]|=wt(ord[j]);
            }
        };
        if(!rank) tree(0);
        else for(int a=0;a<m;a++){
            if(rank==1){tree(1<<a);continue;}
            for(int b=0;b<a;b++){
                if(rank==2){tree((1<<a)|(1<<b));continue;}
                for(int c=0;c<b;c++) tree((1<<a)|(1<<b)|(1<<c));
            }
        }
        assert(best>=0);
        for(int z=0;z<1<<k;z++) if(forest[z]>=0){
            g.see(off!=0,z,forest[z]-best,ord);
            int low=100;
            for(int i=2;i<k;i++) if(z>>i&1) low=min(low,share(ord[i]));
            for(int i=2;i<k;i++) if(z>>i&1) spec[i]=max(spec[i],share(ord[i])+forest[z]-best-low);
        }
        for(int i=0;i<m;i++) g.put(off+u[i],off+w[i],d[i],hard[i]);
        return best;
    }
};
static Full lower(istream& f,const string& ord){
    Full g;Side a,b;
    int sp[8]{},U=0;
    for(int j=2;j<int(ord.size());j++) sp[j]=share(ord[j]);
    U+=a.read(f,ord,0,g,sp);
    U+=b.read(f,ord,a.v,g,sp);
    g.r[0]=a.root;g.r[1]=a.v+b.root;
    g.left=(1<<a.v)-1;
    for(int j=0;j<int(ord.size());j++) g.put(a.at[j],a.v+b.at[j],j<2?-1:sp[j],wt(ord[j]),ord[j]);
    assert(g.n==20 && a.v+b.v==14 && U==(family>=6?7:family==4?4:5));
    return g;
}
using Code=array<unsigned short,19>;
using Word=array<int,14>;
struct Form {
    Code key;
    int left;
    Word map;
};
static int exch(int x){return (x&3)|((x&4)<<1)|((x&8)>>1);}
static int pack(int a,int b,int h,int d){return (((a*16+b)*16+h)*4+d);}
struct Shape {
    const Full& g;
    int degK[14]{},degY[14]{},degH[14]{},above[14]{},port[14]{};
    int ha=0,hb=0,sa=0,sb=0,ka=-1,kb=-1;
    int N=-1,A=-1,B=-1,S=-1;
    int ns[2]{},nodes[2][2]{},core[2]{-1,-1};
    Shape(const Full& g):g(g) {
        REQUIRE(g.n==20);
        for(auto [a,b,d,h,t]:g.e){
            REQUIRE(!t || ((g.left>>a&1) && !(g.left>>b&1)));
            REQUIRE(t || !(((g.left>>a)^(g.left>>b))&1));
            if(t=='s'){sa=a;sb=b;continue;}
            if(t=='h'){ha=a;hb=b;}
            else {
                REQUIRE(0<=d && d<=3);
                REQUIRE(!t || h==wt(t));
                REQUIRE(!t || d==1+share(t));
            }
            for(int x:{a,b}){
                if(h){REQUIRE(d<=2);degH[x]++;port[x]|=h;}
                else{
                    REQUIRE(d==2||d==3);
                    if(d==3) degK[x]++; else degY[x]++;
                }
            }
        }
        for(int x=0;x<14;x++){
            if(degK[x]==1){
                if(ka==-1) ka=x;else {REQUIRE(kb==-1);kb=x;}
                REQUIRE(x!=sa && x!=sb);
            }
            if(degK[x]>=2) REQUIRE(degK[x]==2 && (x==sa||x==sb));
            if(x==g.r[0]||x==g.r[1]){
                REQUIRE(degH[x]>=1 && port[x]==15);
                if(degH[x]==2) core[x==g.r[1]]=x;
                continue;
            }
            if(degH[x]==3){
                int side=1-(g.left>>x&1);
                if(port[x]==15){REQUIRE(core[side]==-1);core[side]=x;}
                else {REQUIRE(ns[side]<2);nodes[side][ns[side]++]=x;}
                above[x]=port[x];
                int full=0,parts=0;
                for(auto [a,b,d,h,t]:g.e) if(a==x||b==x){
                    if(h==port[x]) full++;
                    else {REQUIRE(!(parts&h));parts|=h;}
                }
                REQUIRE(full==1 && parts==port[x]);
            }else if(degH[x]==2){
                for(auto [a,b,d,h,t]:g.e) if((a==x||b==x)&&h) REQUIRE(h==port[x]);
                if(degY[x]==1){
                    if(port[x]==4) {REQUIRE(A<0);A=x;}
                    else if(port[x]==8) {REQUIRE(B<0);B=x;}
                    else {REQUIRE(N<0 && 1<=port[x] && port[x]<=3);N=x;}
                }
            }else {
                REQUIRE(degH[x]==0);
                if(degY[x]==3){REQUIRE(S<0);S=x;}
            }
        }
        REQUIRE(ns[0]==2 && ns[1]==2 && S>=0 && N>=0 && A>=0 && B>=0 && ka>=0 && kb>=0);
        int seen=1<<ka;
        for(int i=0;i<4;i++) for(auto [a,b,d,h,t]:g.e)
            if(d==3 && ((seen>>a&1)||(seen>>b&1))) seen|=1<<a|1<<b;
        for(int x=0;x<14;x++) REQUIRE((seen>>x&1)==!!degK[x]);
        int side=1-(g.left>>N&1);
        REQUIRE(above[nodes[side][0]]==3||above[nodes[side][1]]==3);
        for(int x:{N,A,B}){
            int m=1<<x;
            for(int i=0;i<6;i++) for(auto [a,b,d,h,t]:g.e)
                if(d==2 && !h && ((m>>a&1)||(m>>b&1))) m|=1<<a|1<<b;
            REQUIRE(m>>S&1);
        }
    }
    Form form(int mirror,int ab) const {
        Form out{};
        // The j end of K comes first, or the h end when there is no j.
        int flip=port[kb]==2 || (port[ka]!=2 && port[kb]==1);
        REQUIRE((flip?port[kb]:port[ka])==2 || (flip?port[kb]:port[ka])==1);
        auto& f=out.map;f.fill(-1);
        REQUIRE(core[0]>=0 && core[1]>=0);
        f[core[mirror]]=0;f[core[1-mirror]]=1;
        for(int s=0;s<2;s++){
            auto p=nodes[s^mirror];
            int x=p[0],y=p[1];
            if((ab?exch(above[x]):above[x])>(ab?exch(above[y]):above[y])) swap(x,y);
            f[x]=2+s*2;f[y]=3+s*2;
        }
        f[N]=6;f[A]=7+ab;f[B]=8-ab;f[S]=9;
        f[sa]=10+mirror;f[sb]=11-mirror;f[ka]=12+flip;f[kb]=13-flip;
        for(int i=0;i<14;i++){
            REQUIRE(f[i]>=0);
            if((g.left>>i&1)^mirror) out.left|=1<<f[i];
        }
        out.key[0]=(16*f[g.r[mirror]]+f[g.r[1-mirror]])*256+16*f[mirror?hb:ha]+f[mirror?ha:hb];
        int k=1;
        for(auto [a,b,d,h,t]:g.e) if(t!='h' && t!='s'){
            int x=f[a],y=f[b];
            if(x>y) swap(x,y);
            out.key[k++]=pack(x,y,ab?exch(h):h,d);
        }
        REQUIRE(k==19);
        sort(out.key.begin()+1,out.key.end());
        for(int j=2;j<19;j++) REQUIRE(out.key[j-1]/64!=out.key[j]/64);
        return out;
    }

};

// The 20 columns are indexed directly by original edges: virtual d
// and real E. The auxiliary angular edge has fixed height, delta w=0.
struct Lin {unsigned pos=0,neg=0;};
struct Ties {
    unsigned piv[20]{};
    int rank=0;
    void tie(Lin a,Lin b={}){
        unsigned x=a.pos^a.neg^b.pos^b.neg;
        if(!(a.pos|a.neg|b.pos|b.neg)) return;
        while(x){
            int t=__builtin_ctz(x);
            if(piv[t]) x^=piv[t];
            else {piv[t]=x;rank++;break;}
        }
    }
};
struct Level {
    int labels[8]{},size=0;
    unsigned path[8]{};
    Lin tree[8];
    Ties& ties;
    explicit Level(Ties &t):ties(t){iota(labels,labels+8,0);}
    void add(int a,int b,Lin r){
        if(labels[a]==labels[b]){
            for(int z=path[a]^path[b];z;z&=z-1) ties.tie(r,tree[__builtin_ctz(z)]);
            return;
        }
        int old=labels[b];
        unsigned diff=path[a]^path[b]^(1u<<size);
        tree[size++]=r;
        for(int i=0;i<8;i++) if(labels[i]==old){
            labels[i]=labels[a];path[i]^=diff;
        }
    }
};
struct Lab {
    const Full& g;
    int at[2][8]{},active=0;
    unsigned energy[8]{};
    Ties ties;
    Level near,wide;
    int high=0;
    static bool col(int i){return i==0||i==1||i==4||i==7;}
    static int E(int i){return !i||i>=5;}
    void see(int mask,int value,unsigned rem,unsigned base){
        if(value<0) return;
        for(int a=mask;a;a&=a-1){
            int i=__builtin_ctz(a);
            for(int b=a&(a-1);b;b&=b-1){
                int j=__builtin_ctz(b);
                bool tight=col(i)&&col(j);
                int cap=E(i)+E(j)+int(tight);
                REQUIRE(value<=cap);
                if(value!=cap) continue;
                Lin r{rem&~base,(base&~rem)|energy[i]|energy[j]};
                if(tight) near.add(i,j,r);
                else wide.add(col(i)?0:i,col(j)?0:j,r);
            }
        }
    }
    void side(int s){
        int ms=0,index[18],mark[14]{},pick=-1;
        for(int i=0;i<20;i++) if(!g.e[i].tag && ((g.left>>g.e[i].a&1)!=s))
            index[ms++]=i;
        for(int i=0;i<8;i++) if(active>>i&1) mark[at[s][i]]|=1<<i;
        int ranks=ms+1-__builtin_popcount(s?16383^g.left:g.left);
        REQUIRE(ranks>=0 && ranks<=3);
        vector<pair<int,unsigned>> ways;
        auto attempt=[&](unsigned rem){
            int top=0;
            unsigned missing=0;
            for(unsigned z=rem;z;z&=z-1){
                int i=index[__builtin_ctz(z)];top+=g.e[i].d;missing|=1u<<i;
            }
            ways.emplace_back(top,missing);
        };
        if(ranks==0) attempt(0);
        for(int i=0;i<ms&&ranks;i++){
            if(ranks==1){attempt(1u<<i);continue;}
            for(int j=0;j<i;j++){
                if(ranks==2) attempt(1u<<i|1u<<j);
                else for(int k=0;k<j;k++) attempt(1u<<i|1u<<j|1u<<k);
            }
        }
        sort(ways.rbegin(),ways.rend());
        unsigned base=0;
        for(auto [value,rem]:ways){
            if(value+3<pick) break;
            int count=0,seen=1<<g.r[s],heads[14],tails[14],ids[14];
            for(int j=0;j<ms-ranks;j++){
                bool works=false;
                for(int q=0;q<ms;q++){
                    int i=index[q]; if(rem>>i&1) continue;
                    int a=g.e[i].a,b=g.e[i].b;
                    if(!((seen>>a^seen>>b)&1)) continue;
                    if(seen>>b&1) swap(a,b);
                    heads[j]=a;tails[j]=b;ids[j]=i;
                    seen|=1<<b;count++;works=true;break;
                }
                if(!works) break;
            }
            if(count!=ms-ranks) continue;
            if(pick<0){pick=value;base=rem;}
            else if(pick==value) ties.tie({rem,base});
            int acc[14];copy(mark,mark+14,acc);
            while(count--){
                int i=ids[count],a=heads[count],b=tails[count];
                see(acc[b],value+g.e[i].d-pick,rem|(1u<<i),base);
                acc[a]|=acc[b];
            }
        }
        REQUIRE(pick>=0);high+=pick;
    }
    explicit Lab(const Full& g):g(g),near(ties),wide(ties){
        for(int i=0;i<20;i++) if(g.e[i].tag){
            int a=Full::role(g.e[i].tag);
            at[0][a]=g.e[i].a;at[1][a]=g.e[i].b;
            energy[a]=1u<<i;active|=1<<a;
            if(!E(a)) ties.tie({energy[a],0});
        }
        near.add(0,1,{});
        for(int a:{2,3}) wide.add(0,a,{0,energy[a]});
        side(0);side(1);
        int u=!!energy[5]+!!energy[6],v=!!energy[7];
        REQUIRE(high==2*(2-u)+3*(1-v));
        REQUIRE(near.size==2+v&&wide.size==2+u);
        REQUIRE(ties.rank==20);
    }
};
static ofstream routes;
static map<Code,int> table;
static map<Vec,int> classes;
static void certificate(const Full& g){
    Vec present;
    for(auto e:g.e) if(e.tag) present.push_back(Full::role(e.tag));
    sort(present.begin(),present.end());
    Vec s={family};
    for(int side:{0,1}) for(int x:{0,1}){
        int a=0;
        for(int v:present) if(v>=2) a=max(a,g.ht[side][x][v]-share("shABjxyk"[v]));
        s.push_back(a);
    }
    for(int i:present) for(int j:present) if(j<i){
        s.push_back(max(g.ht[0][i][j],g.ht[1][i][j]));
    }
    classes[s]++;
}
static int add_key(const Code& key){
    auto z=table.emplace(key,int(table.size()));
    return z.first->second;
}
static void accept(const Full& g){
    Shape shape(g);
    certificate(g);
    Lab lab(g);
    routes<<family<<" "<<ordinal;
    for(int ab=0;ab<=(family==4||family==5);ab++) for(int mirror=0;mirror<2;mirror++){
        Form p=shape.form(mirror,ab);
        int a=add_key(p.key),x=0;
        if(family==0||family==2) for(auto e:g.e)
            if(e.tag=='x') x=Graph::paircode(p.map[e.a],p.map[e.b]);
        routes<<" "<<a<<" "<<p.left<<" "<<x;
        if(!ab && !mirror){
            routes<<" ";
            for(int i:p.map) routes<<"0123456789abcd"[i];
        }
    }
    routes<<"\n";
}
static void upper(istream& f){
    int n;f>>n;
    Profile p{};p.n=n;p.read(f);
    if(n==8){
        family=0;ordinal=0;
        int size,count;f>>size>>count;
        while(size--){
            string str;f>>str;
            vector<Byte> z;
            for(int i=0;i<int(str.size());i+=2) z.push_back(16*hexval(str[i])+hexval(str[i+1]));
            for(int i=10;i<int(z.size());i+=3){
                Tree a,b;a.unpack(&z[0],z[i]);b.unpack(&z[5],z[i+1]);assert(!z[i+2]);
                accept(convert(a.arm(),b.arm(),p,"hsABxyjk"));
                ordinal++;
            }
        }
        assert(ordinal==count);
    }else{
        assert(n==7);
        family=p.id==5?1:2;
        int armn,setn,hits,total;f>>armn>>setn>>hits>>total;
        vector<Arm> arms(armn);for(auto& q:arms) q.read(f);
        vector<Vec> sets(setn);for(auto& v:sets){int m;f>>m;v.resize(m);for(auto& i:v) f>>i;}
        ordinal=0;
        while(hits--){
            int l,r,top,q;f>>l>>r>>top;
            for(int j=2;j<7;j++)f>>p.c[j];
            f>>q;assert(q==1);
            if(p.base+top!=11){ordinal+=sets[l].size()*sets[r].size();continue;}
            for(int i:sets[l])for(int j:sets[r]){
                accept(convert(arms[i],arms[j],p,p.id==5?"hsABxjk":"hsABxyj"));
                ordinal++;
            }
        }
        assert(ordinal==total);
    }
    cerr<<"read "<<family<<" keys "<<table.size()<<"\n";
}
int run(int argc,char**argv){
    assert(argc==5);ios::sync_with_stdio(false);
    ifstream f(argv[1]);routes.open(argv[2]);assert(f && routes);
    for(int s=0;s<3;s++) upper(f);
    string ord;
    while(f>>family>>ordinal>>ord) accept(lower(f,ord));
    assert(f.eof());routes.close();
    ofstream out(argv[3]);
    for(const auto& [key,i]:table){
        out<<i;for(int x:key) out<<" "<<x;out<<"\n";
    }
    ofstream cert(argv[4]);
    for(auto& [key,n]:classes){
        cert<<n;for(int x:key) cert<<" "<<x;cert<<"\n";
    }
    cerr<<"all keys "<<table.size()<<" certificates "<<classes.size()<<" rank 20"<<"\n";
    return 0;
}
}
int main(int argc,char**argv){ return m11::run(argc,argv); }
