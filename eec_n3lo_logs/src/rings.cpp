// Project the one-loop and two distinct one-loop blocks onto the original f fan.
#define FIBRE_LIBRARY
#include "fibre.cpp"
#include <functional>
struct Term{int i,j,mask;};
struct Ring{int length;vector<Term> pairs;};
struct Arm{Vec masks,loops;};
using Elev=array<int,8>;
using Link=array<signed char,28>;
vector<Ring> rings;
vector<Arm> sides[3];
vector<Word> energy;
vector<array<Word,N>> angles;
int pnum;
void getdata(){
    cin>>n>>pnum;
    assert(n==5||n==6);
    m=(1<<n)-1;r=n-2;
    for(int l=1;l<=m;l++)
        for(int i=0;i<n;i++)if(l>>i&1)
            for(int j=0;j<i;j++)if(l>>j&1)slots[l].emplace_back(i,j);
    energy.resize(pnum);angles.resize(pnum);
    for(int p=0;p<pnum;p++){
        for(int i=0;i<n;i++){cin>>e[i];energy[p][i]=e[i];}
        for(int i=0;i<n;i++)for(int j=0;j<n;j++){
            cin>>z[i][j];angles[p][i][j]=z[i][j];
        }
        profiles.emplace_back();
    }
    int nr;
    cin>>nr;
    rings.resize(nr);
    for(auto& block:rings){
        int count;
        cin>>block.length>>count;
        assert(block.length<=7);
        block.pairs.resize(count);
        for(auto& item:block.pairs)cin>>item.i>>item.j>>item.mask;
    }
    for(int l=0;l<=7-n;l++){
        int sub;
        cin>>sub;
        sides[l].resize(sub);
        for(auto& side:sides[l]){
            int j;
            cin>>j;side.masks.resize(j);
            for(auto &v:side.masks)cin>>v;
            cin>>j;side.loops.resize(j);
            for(auto &v:side.loops)cin>>v;
        }
    }
    assert(cin.good());
}
struct RingChamber {
    int k;
    int lim[7][7]{};
    int hi=0;
    vector<Elev> ans;
    Elev d{};
    int first=0,maximum=0;
    bool locked(){
        int cols=k;
        Exact E;
        for(int i=0;i<k;i++){
            if(i!=first&&d[i]==maximum){
                Rvec v{};v[i]++;v[first]--;
                E.add(v,cols);
            }
            for(int j=0;j<i;j++)if(d[i]+d[j]-maximum==lim[i][j]){
                Rvec v{};v[i]++;v[j]++;v[first]--;
                E.add(v,cols);
            }
        }
        return E.rank==k;
    }
    void assign(int pos){
        if(pos==k){
            if(locked()){d[7]=maximum;ans.push_back(d);}
            return;
        }
        if(pos<0 || pos>=7)abort();
        if(pos==first){assign(pos+1);return;}
        int bound=min(lim[pos][first],maximum-int(pos<first));
        for(int j=0;j<pos;j++)bound=min(bound,lim[pos][j]+maximum-d[j]);
        for(int x=0;x<=bound;x++){
            bool can=x==maximum;
            for(int j=0;j<k&&!can;j++)if(j!=pos){
                int want=lim[pos][j]+maximum-x;
                if(j<pos||j==first)can=(want==d[j]);
                else can=(want>=0&&want<=maximum);
            }
            if(!can)continue;
            d[pos]=x;
            assign(pos+1);
        }
    }
    vector<Elev> evaluate(const Link& key){
        k=key[0];assert(k>=2 && k<=7);
        int entry=1;
        for(int i=0;i<k;i++)for(int j=0;j<i;j++){
            int t=key[entry++];
            lim[i][j]=lim[j][i]=t;
            if(t!=100)hi=max(hi,t);
        }
        for(maximum=0;maximum<=2*hi;maximum++)for(first=0;first<k;first++){
            d[first]=maximum;
            assign(0);
        }
        return ans;
    }
};
map<Link,vector<Elev>> cache;
struct RingData {
    int id;
    Elev d;
    Vec tight;
    Key h;
};
vector<vector<RingData>> info;
void init_ring(const Lab& q,int i){
    const auto& b=rings[i];
    if(!b.length)return;
    Link l;l.fill(100);l[0]=b.length;
    for(auto [j,k,mask]:b.pairs){
        int t=q.val[mask];assert(0<=t&&t<10);
        if(j<k)swap(j,k);
        l[1+j*(j-1)/2+k]=t;
    }
    auto [it,newkey]=cache.try_emplace(l);
    if(newkey)it->second=RingChamber{}.evaluate(l);
    for(const auto& vals:it->second){
        RingData v;v.d=vals;v.id=i;v.h.fill(-100);
        for(auto [j,k,mask]:b.pairs){
            int term=vals[j]+vals[k]-vals[7];
            assert(term<=q.val[mask]);
            if(term==q.val[mask])v.tight.push_back(mask);
            for(auto [u,t]:slots[mask]){
                int a=hdr(u,t);
                v.h[a]=max(int(v.h[a]),term);
            }
        }
        info[i].push_back(move(v));
    }
}

using U32=uint32_t;
using U64=uint64_t;
struct ArmCase {
    int number,layer;
    Key h;
    U32 bits,possible;
    vector<const RingData*> blocks;
};
struct LGroup {
    U32 bits,possible;
    vector<ArmCase> cases;
};
using Bank=vector<LGroup>;
map<U32,bool> tested;
U32 thermal;
U32 wire[N][N];
bool spans(U32 mask,int p){
    auto [it,added]=tested.try_emplace(mask);
    if(!added)return it->second;
    mask|=thermal;
    const auto& ang=angles[p];
    for(int i=1;i<n;i++)for(int j=0;j<i;j++){
        // reach j from i using only active edges of sufficient height
        int reach=1<<i;
        for(int pass=0;pass<n;pass++){
            int old=reach;
            for(int u=0;u<n;u++)if(reach>>u&1)for(int v=0;v<n;v++)if(u!=v)
                if((wire[u][v]&mask)&&ang[u][v]>=ang[i][j])reach|=1<<v;
            if(reach==old||((reach>>j)&1))break;
        }
        if(!((reach>>j)&1))return it->second=false;
    }
    return it->second=true;
}
Bank getarms(int p,int layer){
    const Lab& q=profiles[p];
    auto& arms=sides[layer];
    Bank out;
    map<pair<U32,U32>,int> lut;
    for(int t=0;t<(int)arms.size();t++){
        auto& h=arms[t];
        if(!layer&&h.loops.size())abort();
        ArmCase c{};c.number=t;c.layer=layer;
        function<void(int)> visit=[&](int j){
            if(j<(int)h.loops.size()){
                for(auto& item:info[h.loops[j]]){
                    c.blocks.push_back(&item);
                    visit(j+1);
                    c.blocks.pop_back();
                }
                return;
            }
            c.h=shape_key(q,h.masks);
            c.bits=c.possible=0;
            for(auto part:c.blocks)
                for(int i=4;i<4+n*(n-1)/2;i++)c.h[i]=max(c.h[i],part->h[i]);
            for(int i=1;i<n;i++){
                if(i>=2&&c.h[hdr(i,0)]<=q.a&&c.h[hdr(i,1)]<=q.b)c.possible|=1u<<i;
                for(int j=0;j<i;j++){
                    int cap=energy[p][i]+energy[p][j]+angles[p][i][j];
                    assert(c.h[hdr(i,j)]<=cap);
                    if(c.h[hdr(i,j)]==cap)c.bits|=wire[i][j];
                }
            }
            if(__builtin_popcount(c.possible)<2)return;
            auto [it,added]=lut.try_emplace({c.bits,c.possible},out.size());
            if(added)out.push_back({c.bits,c.possible,{}});
            out[it->second].cases.push_back(c);
        };
        visit(0);
    }
    return out;
}
bool vmatch(const Fibre& f,const ArmCase& x,const ArmCase& y,const Lab& lab){
    const auto& l=sides[x.layer][x.number];
    const auto& t=sides[y.layer][y.number];
    Tree ms;
    set_union(l.masks.begin(),l.masks.end(),t.masks.begin(),t.masks.end(),back_inserter(ms));
    vector<const RingData*> blocks=x.blocks;
    blocks.insert(blocks.end(),y.blocks.begin(),y.blocks.end());
    int d=r+ms.size();
    for(auto g:blocks)d+=rings[g->id].length;
    assert(d<K);
    Exact A;
    Rvec rep[K]{};
    bool seen[K]{};
    auto feed=[&](int mask,int value,Rvec a){
        for(auto [i,j]:slots[mask]){
            int k=var(i,j);
            if(!(f.used>>(k-r)&1)||hh[i][j]!=value)continue;
            if(!seen[k]){seen[k]=true;rep[k]=a;}
            else{
                Rvec row{};
                for(int q=r;q<d;q++)row[q]=a[q]-rep[k][q];
                A.add(row,d);
            }
        }
    };
    int off=r;
    for(int q:ms){
        Rvec v{};v[off++]=1;feed(q,lab.val[q],v);
    }
    for(auto g:blocks){
        auto& ring=rings[g->id];
        int first=0;
        while(first<ring.length&&g->d[first]!=g->d[7])first++;
        assert(first<ring.length);
        for(int j=first+1;j<ring.length;j++)if(g->d[j]==g->d[7]){
            Rvec row{};row[off+j]=1;row[off+first]=-1;
            A.add(row,d);
        }
        for(auto [i,j,mask]:ring.pairs){
            Rvec v{};v[off+i]++;v[off+j]++;v[off+first]--;
            feed(mask,g->d[i]+g->d[j]-g->d[7],v);
        }
        off+=ring.length;
    }
    if((int)f.eq.size()+A.rank<d-1)return false;
    for(auto& v:f.eq){
        Rvec row{};
        for(int i=0;i<r;i++)row[i]=v[i];
        for(int i=r;i<r+n*(n-1)/2;i++)if(v[i]){
            assert(seen[i]);
            for(int q=r;q<d;q++)row[q]+=v[i]*rep[i][q];
        }
        A.add(row,d);
    }
    assert(A.rank<d);
    return A.rank==d-1;
}

#ifndef RING_LIBRARY
int main(){
    ios::sync_with_stdio(false);cin.tie(nullptr);
    slots.resize(BIT);
    getdata();
    enum_forests(2,Forest{});
    for(int i=0;i<n;i++)for(int j=0;j<i;j++)
        wire[i][j]=wire[j][i]=1u<<(hdr(i,j)-4);
    for(int p=0;p<pnum;p++){
        const auto& q=profiles[p];
        a=q.a;b=q.b;S=q.S;w=q.w;
        info.clear();info.resize(rings.size());tested.clear();thermal=0;
        for(int i=1;i<n;i++)if(-energy[p][i]==angles[p][0][i])thermal|=wire[i][0];
        Z nopts=0;
        for(int i=0;i<(int)rings.size();i++){
            init_ring(q,i);nopts+=info[i].size();
        }
        Bank banks[3];
        for(int l=0;l<=7-n;l++)banks[l]=getarms(p,l);
        unordered_map<Key,vector<Fibre>,KeyHash> table;
        for(int ll=0;ll<=(7-n)/2;ll++){
            int rr=7-n-ll;
            Z raw=0,passed=0,comb=0,locked=0;
            for(auto& X:banks[ll])for(auto& Y:banks[rr]){
                if(ll==rr && &X>&Y)continue;
                if(__builtin_popcount(X.possible&Y.possible)<2)continue;
                raw+=Z(X.cases.size())*Y.cases.size();
                if(!spans(X.bits|Y.bits,p))continue;
                for(auto& u:X.cases)for(auto& v:Y.cases){
                    if(&X==&Y && &u>&v)continue;
                    if(u.blocks.empty()&&v.blocks.empty())continue;
                    Key key=u.h;
                    for(int i=1;i<n;i++)for(int j=0;j<i;j++){
                        int k=hdr(i,j);
                        key.at(k)=max(key.at(k),v.h.at(k));
                        hh[i][j]=hh[j][i]=key.at(k)<-50?NEG:key.at(k);
                    }
                    if(!prefilter())continue;
                    passed++;
                    auto [it,fresh]=table.try_emplace(key);
                    if(fresh)it->second=fibre();
                    for(auto& g:it->second){
                        comb++;
                        if(!vmatch(g,u,v,q))continue;
                        locked++;
                        cout<<"X "<<p<<" "<<ll<<" "<<u.number<<" "<<v.number;
                        for(auto t:g.p)cout<<' '<<t;
                        for(auto& arm:{&u,&v})for(auto part:arm->blocks){
                            cout<<' '<<part->id;
                            for(int i=0;i<rings[part->id].length;i++)cout<<' '<<part->d[i];
                        }
                        cout<<'\n';
                    }
                }
            }
            cout<<"S "<<p<<" "<<ll<<" "<<nopts<<" "<<raw<<" "<<passed<<" "<<table.size()<<" "<<comb<<" "<<locked<<'\n';
            cerr<<"case "<<p<<" "<<ll<<" "<<banks[ll].size()<<" "<<banks[rr].size()<<" variants "<<nopts
                <<" pairs "<<raw<<" passed "<<passed<<" keys "<<table.size()<<" checked "<<comb<<" kept "<<locked<<endl;
        }
    }
}
#endif
