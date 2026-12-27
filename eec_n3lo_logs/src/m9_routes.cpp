// Exact minimum-tree routing and the full marked 14-vertex graph, section 117.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <iostream>
#include <map>
#include <fstream>
#include <set>
#include <sstream>
#include <string>
#include <tuple>
#include <unordered_map>
#include <vector>
using namespace std;
using B=unsigned char;
using VI=vector<int>;
int bit(int i){return 1<<i;}
int pc(int i){return __builtin_popcount(i);}
int lo(int m){assert(m);return __builtin_ctz(m);}
struct Edge {int u,v,d,h=0,q=9,ix=-1;};
int far(const Edge& e,int i){return e.u^e.v^i;}
struct UF{
    int p[15];
    UF(){for(int i=0;i<15;++i)p[i]=i;}
    int find(int i){while(p[i]!=i)i=p[i];return i;}
    bool add(int i,int j){i=find(i);j=find(j);if(i==j)return false;p[j]=i;return true;}
};
struct Arm{
    int nv,root,ne,port[8],height[8][8]{},top=0;
    Edge edges[13];
    Arm(const B *data,int n){
        nv=*data++;root=*data++;ne=(nv*3-1-n)/2;
        for(int j=0;j<n;j++)port[j]=*data++;
        int sum=0;
        for(int j=0;j<ne;++j){edges[j]={data[0],data[1],data[2]};sum+=data[2];data+=3;}
        assert(nv<14&&ne<=13);
        // All minimal trees, by the omitted 0..3 chords. For an edge,
        // the union of its downstream leaf masks is the support of its mean.
        int k=ne-nv+1;
        int opt=0;
        VI trees;
        
        for(int t=bit(k)-1;t<bit(ne);){
            int w=0;for(int x=t;x;x&=x-1)w+=edges[lo(x)].d;
            if(w>=opt){
                UF u;bool ok=true;
                for(int j=0;j<ne&&ok;++j)if(!(t&bit(j)))ok=u.add(edges[j].u,edges[j].v);
                if(ok){
                    if(w>opt)trees.clear(),opt=w;
                    trees.push_back(t);
                }
            }
            if(!k)break;
            int a=t&-t,b=t+a;t=b|((b^t)/a>>2);
        }
        assert(!trees.empty());top=opt;
        // Minimum bottleneck on the complement of each edge gives the
        // variance exponent. A bridge has zero fluctuations.
        int inc[14]{},down[14]{};
        for(int j=0;j<ne;++j){
            auto& e=edges[j];inc[e.u]|=bit(j);inc[e.v]|=bit(j);
            for(int h=e.d;h<=3;h++){
                UF s;
                for(int t=0;t<ne;t++)if(t!=j&&edges[t].d<=h)s.add(edges[t].u,edges[t].v);
                if(s.find(e.u)==s.find(e.v)){e.q=h;break;}
            }
        }
        for(int j=0;j<n;j++)down[port[j]]|=bit(j);
        for(int t:trees){
            int mask[14],queue[14],parent[14];
            copy(down,down+nv,mask);int size=1;queue[0]=root;parent[root]=0;
            for(int j=0;j<size;j++){
                int a=queue[j];
                for(int z=inc[a]&~t&~parent[a];z;z&=z-1){
                    int i=lo(z),b=far(edges[i],a);
                    queue[size++]=b;parent[b]=bit(i);

                }
            }
            assert(size==nv);
            for(int j=size-1;j;j--){
                int a=queue[j];auto&e=edges[lo(parent[a])];e.h|=mask[a];mask[far(e,a)]|=mask[a];
            }
        }
        // Grounded Green matrix: eliminate conductances by positive star-mesh
        // updates, then undo the Schur complements, keeping only valuations.
        const int inf=999;
        int C[14][14],G[14][14],piv[14];
        for(int i=0;i<nv;i++)for(int j=0;j<nv;j++)C[i][j]=G[i][j]=inf;
        for(int i=0;i<ne;i++){
            auto e=edges[i];C[e.v][e.u]=C[e.u][e.v]=min(C[e.u][e.v],e.d);
        }
        for(int i=0;i<nv;i++)if(i!=root){
            int d=inf;
            for(int a=0;a<nv;a++)if(a>i||a==root)d=min(d,C[i][a]);
            assert(d<inf);piv[i]=d;
            for(int a=0;a<nv;a++)if(a>i||a==root)
                for(int b=a+1;b<nv;b++)if(b>i||b==root)
                    C[b][a]=C[a][b]=min(C[a][b],C[i][a]+C[i][b]-d);
        }
        for(int i=nv-1;i>=0;i--)if(i!=root){
            G[i][i]=-piv[i];
            for(int a=i+1;a<nv;a++)if(a!=root){
                for(int b=i+1;b<nv;b++)if(b!=root)
                    G[a][i]=G[i][a]=min(G[i][a],C[i][b]-piv[i]+G[b][a]);
                G[i][i]=min(G[i][i],C[i][a]-piv[i]+G[a][i]);
            }
        }
        for(int i=0;i<n;i++)for(int j=0;j<n;j++)height[i][j]=max(0,-G[port[i]][port[j]]);
    }
};
struct Reader{
    unordered_map<string,Arm> bank;
    const Arm& arm(const B*&p,int n){
        int size=2+n+3*((3*p[0]-1-n)/2);auto mark=p;
        p+=size;string k(1,(char)n);k.append((const char*)mark,size);
        return bank.try_emplace(k,mark,n).first->second;
    }
};
struct Graph{
    unsigned rid;
    int green[8][8]{};
    int tag,n,soft,hard,E,share,wt,nv0,r[2],legs[8][2],c[8],lam[8][8]{},spec[8]{},deg[14]{};
    int adj[14]{},msk[14]{},near=0,sc=0,U=0;
    Edge edges[20];int P=-1,W=-1;
    Graph(Reader& read,unsigned id,const B* p):rid(id){
        tag=*p++;wt=*p++;n=*p++;soft=*p++;hard=1-soft;E=*p++;share=*p++;
        for(int i=2;i<n;i++)c[i]=share>>(i-2)&1;
        c[0]=c[1]=0;
        int count=0;
        const auto&a=read.arm(p,n);const auto&b=read.arm(p,n);
        U=a.top+b.top;nv0=a.nv;
        assert(a.nv+b.nv==14);
        for(int s=0;s<2;s++){
            const auto& y=s?b:a;int off=s?nv0:0;
            r[s]=off+y.root;
            for(int i=0;i<n;i++)legs[i][s]=off+y.port[i];
            for(int j=0;j<y.ne;j++){
                auto e=y.edges[j];e.u+=off;e.v+=off;e.h&=~E;
                edges[count++]=e;
            }
        }
        auto&g=green;
        for(int i=0;i<n;i++)for(int j=0;j<n;j++)g[i][j]=max(a.height[i][j],b.height[i][j]);
        for(int i=0;i<n;i++) for(int j=0;j<n;j++)if(i!=j){
            lam[i][j]=max(0,g[i][j]-(E>>i&1)-(E>>j&1));
        }
        for(int k=0;k<n;k++)for(int i=0;i<n;i++)for(int j=0;j<n;j++)
            lam[i][j]=max(lam[i][j],min(lam[i][k],lam[k][j]));
        for(int i=0;i<n;i++)lam[i][i]=1;
        assert(lam[0][1]==1);
        for(int i=0;i<n;i++){
            if(i>=2){
                spec[i]=c[i];
                for(int j=2;j<n;j++)spec[i]=max(spec[i],c[i]+g[i][j]-c[j]);
            }else spec[i]=i==soft?2:1;
            edges[count++]={legs[i][0],legs[i][1],spec[i],E&bit(i)?0:bit(i),9,i};
        }
        assert(count==20);
        for(const auto* v:{&a,&b}){
            for(int i:{soft,hard}){
                int val=0;
                for(int l=2;l<n;l++)val=max(val,v->height[i][l]-c[l]);
                assert(val==(i==soft));
            }
        }
        for(int i=0;i<20;i++){
            auto&e=edges[i];
            assert(e.u!=e.v&&e.d<=3);
            for(int a:{e.u,e.v}){++deg[a];adj[a]|=bit(i);}
            if(e.h==0&&e.ix!=soft){sc++;msk[e.u]++;msk[e.v]++;}
        }
        for(int i=0;i<14;i++)assert(deg[i]==3-(i==r[0]||i==r[1]));
    }
    string describe(){
        ostringstream d;
        for(int i=0;i<20;i++){auto e=edges[i];
            d<<e.u<<','<<e.v<<','<<e.d<<','<<e.h<<','<<e.q<<','<<e.ix<<';';}
        return d.str();
    }
    string test(){
        for(int i=0;i<20;i++)if(edges[i].ix<0&&edges[i].q<2&&!edges[i].h)return "low_soft";
        for(int i=0;i<20;i++){
            auto e=edges[i];if(e.ix==soft)continue;
            if(!e.h&&e.d!=2)return "soft_not_2";
            if(e.h&&e.d>0){
                for(int t=e.h;t;t&=t-1)if(lam[lo(e.h)][lo(t)]!=1)return "diff_class";
            }
        }
        int yes=0;
        for(int v:legs[soft]){
            int hit=0,real=0;
            for(int m=adj[v];m;m&=m-1){
                auto e=edges[lo(m)];
                if(e.h&&e.d==2)++hit;
                if(e.h&&e.ix>=2)++real;
            }
            if(hit==2){P=v;yes++;near=real;}else W=v;
        }
        if(yes!=1)return "no_P";
        if(near!=1)return "no_j";
        int number=0;
        for(int i=0;i<20;i++){auto e=edges[i];if(e.h&&e.d==2)number++;}
        if(number!=2)return "other_2";
        if(msk[W]!=0&&msk[W]!=2)return "bad_W";
        if(sc!=(msk[W]?4:3))return "not_Y";
        int counts[4]{},Z=-1;
        for(int v=0;v<14;v++){counts[msk[v]]++;if(msk[v]==3)Z=v;}
        if(counts[1]!=3||counts[3]!=1||counts[2]!=int(msk[W]==2))return "not_Y_shape";
        for(int m=adj[Z];m;m&=m-1){
           auto e=edges[lo(m)];int w=far(e,Z);
           if(msk[w]!=1&&w!=W)return "not_Y_adj";
        }
        return msk[W]?"Y-W":"Y-D";
    }
    int Z=-1,TheJ=-1,a1=-1,b1=-1,n1=-1,wide=-1,rest=-1,split=-1,loop=0;
    int cl[8]{},count[8]{};
    string kind,route;
    int side(int v)const{return v>=nv0;}
    int end(int v){
        int t=-1;
        for(int m=adj[v];m;m&=m-1){
            auto e=edges[lo(m)];
            if(!e.h)continue;
            if(!e.d)return -2;
            int x=cl[lo(e.h)];
            if(t<0)t=x;else if(t!=x)return -3;
        }
        return t;
    }
    string classify(){
        int nj=0,ang=0,extra=0;
        for(int i=0;i<n;i++){
            int ix=i,height=0;
            for(int j=0;j<n;j++){
                if(lam[i][j]>1)return "lambda";
                if(lam[i][j])ix=min(ix,j);
                if(j<i)height=max(height,lam[i][j]);
            }
            ang+=height;
            if(i>=2&&c[i]!=(E>>i&1)+lam[i][hard])return "c";
            cl[i]=ix;
            if(!(E&bit(i)))count[ix]++;
        }
        int N=cl[hard];
        if(ang+2*pc(E)+U!=9)return "slope";
        for(int i=0;i<n;i++)if(count[i]){
            nj++;
            if(count[i]>(i==N?2:1)){extra++;split=i;}
            if(i!=N){if(wide<0)wide=i;else rest=i;}
        }
        if(nj!=3||count[N]<2||extra>1)return "njet";
        for(int i=0;i<20;i++){
            auto e=edges[i];
            if(e.d>2)return "d3";
            if(e.h&&e.d==2){
                if(e.q<2||pc(e.h)!=1||cl[lo(e.h)]!=N)return "near2";
                if(TheJ<0)TheJ=lo(e.h);
                if(TheJ!=lo(e.h)||TheJ<2)return "jidx";
            }
        }
        if(msk[P])return "nP";
        for(int v=0;v<14;v++){
            if(msk[v]==3)Z=v;
            if(msk[v]!=1)continue;
            int t=end(v);if(t<0)return "leaf"+to_string(t);
            if(t==N)n1=v;else if(t==wide)a1=v;else if(t==rest)b1=v;
        }
        if(min({n1,a1,b1})<0)return "tty";
        int branch=-1;
        if(msk[W]){
            for(int t=adj[W];t;t&=t-1){
                int a=far(edges[lo(t)],W);if(a!=P&&a!=Z)branch=end(a);
            }
            if(branch<0)return "Wbad";
            kind=branch==N?"WN":"WA";
        }else{
            branch=end(W);
            if(branch<0)return "D"+to_string(branch);
            if(branch==N)return "DN";
            kind="D";
        }
        // Remove all purely soft lines, leaving hard graphs on both banks.
        int H=0,V=0;
        for(int i=0;i<20;i++)if(edges[i].ix<0&&edges[i].h)H|=bit(i);
        for(int v=0;v<14;v++)if(msk[v]<2)V|=bit(v);
        int rank=pc(H)-pc(V)+2;
        if(rank!=1-extra)return "rank";
        int cc=0;
        for(int omit=-1;omit<20;omit++){
            if(omit>=0&&(!(H&bit(omit))||!rank))continue;
            int t=omit<0?H:H^bit(omit);
            UF u;for(int m=t;m;m&=m-1){auto e=edges[lo(m)];u.add(e.u,e.v);}
            bool ok=true;
            for(int m=V;m;m&=m-1)if(u.find(lo(m))!=u.find(r[side(lo(m))])){ok=false;break;}
            if(omit<0&&!ok)return "connect";
            if(omit>=0&&ok){loop|=bit(omit);cc=max(cc,edges[omit].d);}
        }
        if(rank){
            if(cc!=1)return "not1";
            for(int m=loop;m;m&=m-1){
                auto e=edges[lo(m)];if(e.d<cc)continue;
                if(split<0)split=cl[lo(e.h)];else if(split!=cl[lo(e.h)])return "cross";
            }
        }
        if(branch==rest||(branch==N&&split==rest))swap(wide,rest),swap(a1,b1);
        route=string(rank?"V":"R")+(split==N?"N":split==wide?"A":"B");
        if(branch!=N&&branch!=wide)return "branch";
        int treecuts=0;
        for(int x=loop;;x&=x-1){
            if(loop&&edges[lo(x)].d<cc){if(pc(x)==1)break;continue;}
            int T=H^(!loop?0:bit(lo(x)));
            int q[14],parent[14],sz=2;q[0]=r[0];q[1]=r[1];parent[q[0]]=parent[q[1]]=0;
            for(int i=0;i<sz;i++){
                int v=q[i];for(int m=adj[v]&T&~parent[v];m;m&=m-1){
                    int w=far(edges[lo(m)],v);q[sz++]=w;parent[w]=bit(lo(m));
                }
            }
            for(int v:{n1,a1,b1,W}){
                if(msk[v]>=2)continue;
                int l=end(v),b=v,length=0;
                while(parent[b]){
                    auto e=edges[lo(parent[b])];if(e.d>1)return "hit2";
                    if(e.d==1&&cl[lo(e.h)]!=l)return "path";
                    length+=e.d;
                    b=far(e,b);
                }
                if(!length)return "null";
            }
            treecuts++;
            if(pc(x)<=1)break;
        }
        if(!treecuts)return "noT";

        // Check the actual line available for each orientation flip.
        auto opposite=[&](int a,int b){
            int p=0,joint=0,times=0,labels=0;
            for(int v:{a,b})if(v>=0)for(int m=adj[v];m;m&=m-1){
                auto e=edges[lo(m)];if(!e.h)continue;
                int u=far(e,v);
                if(u==a||u==b){joint++;continue;}
                p|=bit(side(u));times++;
                labels|=e.h;
            }
            return p==3&&times==2&&joint==(b<0?0:2)&&pc(labels)==1;
        };
        if(!opposite(P,-1))return "notmove";
        if(split!=wide&&!opposite(a1,kind=="D"?W:-1))return "noA";
        if(split!=rest&&!opposite(b1,-1))return "noB";
        if(kind=="D"&&split!=wide&&side(a1)!=side(W))return "Dopp";
        for(int v:{a1,b1}){
            if(end(v)==split)continue;
            for(int i=0;i<20;i++){
                auto e=edges[i];if(!e.h||!e.d||cl[lo(e.h)]!=end(v))continue;
                if(e.u!=v&&e.v!=v&&!(v==a1&&kind=="D"&&(e.u==W||e.v==W)))return "notfree";
                if(e.q==1)return "inloop";
            }
        }
        return route+"_"+kind;
    }


    string profile(){
        string out="face ";
        out+=loop?"V":split==cl[hard]?"N":"A";
        out+=char('0'+pc(E)-1);out+=" ";
        // s,h; two (three) wide leaves; near j, optional k; pure soft cuts.
        int order[8],k=0;order[k++]=soft;order[k++]=hard;
        for(int t:{wide,rest})for(int i=2;i<n;i++)if(!(E&bit(i))&&cl[i]==t)order[k++]=i;
        order[k++]=TheJ;
        for(int i=2;i<n;i++)if(i!=TheJ&&!(E&bit(i))&&cl[i]==cl[hard])order[k++]=i;
        for(int i=2;i<n;i++)if(E&bit(i))order[k++]=i;
        assert(k==n);
        for(int i=0;i<n;i++)for(int j=0;j<i;j++)out+=char('0'+green[order[i]][order[j]]);
        return out;
    }
    // Decorated incidence table, with the two ordered current vertices.
    // Only P,W,Z,a1,b1 can change side. n1 is fixed.
    string signature(int mirror,bool flip){
        const int aa=flip?b1:a1,bb=flip?a1:b1;
        const int A=flip?rest:wide;
        int mapv[14],block[14],col[20];fill(mapv,mapv+14,-1);
        int at=0;
        for(int v:{r[mirror],r[mirror^1],P,W,Z,n1,aa,bb}){
            assert(mapv[v]<0);mapv[v]=at++;
        }
        for(int i=0;i<20;i++){
            auto e=edges[i];
            col[i]=(e.ix==hard?7:e.ix==soft?6:!e.h?5:e.d==2?4:!e.d?0:
                       cl[lo(e.h)]==cl[hard]?1:cl[lo(e.h)]==A?2:3);
        }
        pair<int,int> order[6];int nrest=0;
        for(int v=0;v<14;v++)if(mapv[v]==-1){
            int w=(side(v)^mirror)+1;array<int,3> root{};int u=0;
            for(int t=adj[v];t;t&=t-1){
                int i=lo(t),a=mapv[far(edges[i],v)];
                root[u++]=(a+1)*8+col[i];
            }
            sort(root.begin(),root.end());
            for(int e:root)w=80*w+e;
            order[nrest++]={w,v};
        }
        assert(nrest==6);
        sort(order,order+6);
        string head=route+"_"+kind+"_"+char('0'+(side(n1)^mirror));
        for(int i=0;i<6;i++){
            head+=char('0'+(side(order[i].second)^mirror));
            block[i]=order[i].second;
        }
        string best;
        auto rec=[&](auto&self,int i)->void{
            if(i<6){
                int j=i+1;
                while(j<6&&order[i].first==order[j].first)j++;
                do{
                    for(int u=i;u<j;u++)mapv[block[u]]=u+8;
                    self(self,j);
                }while(next_permutation(block+i,block+j));
                return;
            }
            uint16_t ed[20];
            for(int j=0;j<20;j++){
                int a=mapv[edges[j].u],b=mapv[edges[j].v];if(a>b)swap(a,b);
                ed[j]=(a*16+b)*8+col[j];
            }
            sort(ed,ed+20);
            string out=head;
            for(int a:ed){out+=char(a/256);out+=char(a%256);}
            if(best.empty()||out<best)best=out;
        };
        rec(rec,0);
        return best;
    }
    int word(int mirror,bool flip){
        int aa=flip?b1:a1,bb=flip?a1:b1;
        return (side(P)*8+side(Z)*4+side(aa)*2+side(bb))^(mirror?15:0);
    }

};

struct Group{int mask=0,sizes=0,seen=0;uint64_t witness[16]{};};
int template_mask(const string& id,int observed){
    bool D=id[3]=='D',WN=!D&&id[4]=='N';
    int sigma=id.back()-'0',m=0;
    for(int k=0;k<16;k++){
        int w=(k>>3)^1,z=k>>2&1,a=k>>1&1,b=k&1;
        if(D&&id[1]!='A'&&w!=a)continue;
        if(WN&&w!=z)continue;
        if(!D&&!WN&&w!=z&&(w!=a||(z!=sigma&&z!=b)))continue;
        if(z!=sigma&&z!=a&&z!=b)continue;
        int fix=(id[1]=='A'?(D?10:2):id[1]=='B'?1:0);
        for(int t=observed;t;t&=t-1)if(!((k^lo(t))&fix))m|=bit(k);
    }
    return m;
}

string showhex(int m){char p[16];sprintf(p,"%04x",m);return p;}
int main(int argc,char**argv){
    assert(argc==3);
    FILE* f=fopen(argv[1],"rb");assert(f);
    Reader read;
    map<string,int> stats;
    unordered_map<string,Group> buckets;
    int rows=0;
    for(;;){
        unsigned ix;B buf[100];
        if(fread(&ix,4,1,f)!=1)break;
        assert(fread(buf,1,6,f)==6);int n=buf[2];
        assert(fread(buf+6,1,64-n,f)==64-n);
        Graph g(read,ix,buf);rows++;
        auto k=g.test();assert(k[0]=='Y');k=g.classify();if(k[0]!='R'&&k[0]!='V'){cerr<<"failed "<<k<<" "<<g.tag<<" "<<ix<<" "<<g.describe()<<"\n";return 1;}
        stats["raw "+to_string(g.tag)+" "+k]++;
        stats[g.profile()]++;
        stats["weights "+to_string(g.tag)] += g.wt;
        for(int mirror:{0,1}){
            bool sw=(g.kind=="WN"&&g.route[1]=='N');
            string key=g.signature(mirror,false);
            int w=bit(g.word(mirror,false));
            bool flip_chosen=false;
            if(sw){
                string b=g.signature(mirror,true);
                if(b==key)w|=bit(g.word(mirror,true));
                if(b<key){key=b;w=bit(g.word(mirror,true));flip_chosen=true;}
            }
            Group& z=buckets[key];
            z.seen++;z.mask|=w;z.sizes|=bit(g.n);
            bool single=g.kind=="WN"&&g.route[1]=='N';
            for(int m=w;m;m&=m-1){
                int word=lo(m);
                int swap_ab=flip_chosen||g.word(mirror,false)!=word;
                assert(!swap_ab||single);
                if(!z.witness[word])z.witness[word]=((uint64_t(ix)+1)<<7)|(g.tag<<2)|(mirror<<1)|swap_ab;
            }
        }
    }

    assert(!ferror(f));fclose(f);
    vector<string> keys;for(auto&kv:buckets)keys.push_back(kv.first);
    sort(keys.begin(),keys.end());
    ofstream out(argv[2]);assert(out);
    for(auto&k:keys){
        auto&g=buckets.at(k);
        string h=k.substr(0,k.size()-46);
        string m="mask "+h+" "+showhex(g.mask)+" "+showhex(g.sizes);
        stats[m]++;
        if(template_mask(h,g.mask)!=g.mask){
            cerr<<"word "<<h<<" "<<showhex(g.mask)<<" "<<showhex(template_mask(h,g.mask))<<"\n";return 2;
        }
        int high=(h[0]=='R'?8:7);assert(g.sizes&bit(high));
        out<<h<<" "<<k.substr(k.size()-46,6)<<" ";
        for(int i=0;i<40;i+=2){
            auto p=(const B*)k.data()+k.size()-40+i;
            out<<showhex(p[0]*256+p[1]).substr(1);
        }
        out<<" "<<showhex(g.mask)<<" "<<g.seen;
        for(int x=g.mask;x;x&=x-1)out<<" "<<g.witness[lo(x)];
        out<<"\n";
    }
    out.close();assert(out);
    for(auto&[k,v]:stats)cout<<k<<" "<<v<<"\n";
    cerr<<rows<<" records "<<buckets.size()<<" groups\n";
}
