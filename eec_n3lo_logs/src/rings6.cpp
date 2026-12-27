// Six real legs and two independent multiscale cycles.
// Read integer external profiles. One worker processes one profile at a time.
// Use the grounded tree separator and integer elimination without modifying
// its main program or sharing any cached state with the tree enumeration.
#define TREE_GROUND_LIB
#include "grounded.cpp"
#ifdef NDEBUG
#error "This certificate requires assertions"
#endif

namespace six {
constexpr int full=63, npairs=15;
using Height=uint32_t;
using Bits=uint16_t;
using Byte=unsigned char;
using Box=array<Byte,8>;
using Bound=array<Byte,22>;
struct Pair { int lo,hi; };
Pair ends[npairs];
Bits pairs[64]{};
int pop(int s){return __builtin_popcount(unsigned(s));}
int first(int s){assert(s);return __builtin_ctz(unsigned(s));}
void initpairs(){
    for(int i=1;i<6;i++)for(int j=0;j<i;j++){
        int id=offset(i,j);ends[id]={j,i};
        for(int mask=1;mask<=full;mask++)
            if((mask>>i&1)&&(mask>>j&1))pairs[mask]|=1<<id;
    }
}
int get(Height h,int p){return int(h>>(p*2))&3;}
Height join(Height a,Height b){
    // Bit-sliced maximum, 15 entries, two bits for each.
    constexpr Height low=0x15555555u;
    Height g=((a>>1)&~(b>>1)) | (~((a^b)>>1)&a);
    g&=low;
    return (a&(3u*g))|(b&~(3u*g));
}
Bits equal(Height a,Height b){
    Bits t=0;
    for(int i=0;i<npairs;i++)if(get(a,i)==get(b,i))t|=1<<i;
    return t;
}
Height maskpowers[64][4]{};
struct Term{int i,j,mask;};
struct Ring{
    Masks parts;
    vector<Term> terms;
    int len()const{return int(parts.size())+1;}
};
struct Side{
    Masks bridges,cycles;
    bool operator<(const Side& y)const{
        return tie(bridges,cycles)<tie(y.bridges,y.cycles);
    }
};
vector<Ring> rings;
map<Masks,int> index_of;
vector<int> roots[64];
vector<Side> catalogue[64][3];
bool generated[64][3]{};
void enumerate(Masks& parts,int rest){
    if(parts.size()>=2 && parts.front()<parts.back() && pop(full^rest)>=3){
        Ring z;z.parts=parts;
        for(int i=0;i<z.len();i++){
            int mask=0;
            for(int j=i+1;j<z.len();j++){
                mask|=parts[j-1];
                if(pairs[mask])z.terms.push_back({i,j,mask});
            }
        }
        assert(z.terms.size()>=2 && z.len()<=7);
        roots[full^rest].push_back(int(rings.size()));
        assert(index_of.emplace(parts,int(rings.size())).second);
        rings.push_back(move(z));
    }
    for(int q=rest;q;q=(q-1)&rest){
        parts.push_back(q);enumerate(parts,rest^q);parts.pop_back();
    }
}
void append(Side& dst,const Side& sub){
    dst.bridges.insert(dst.bridges.end(),sub.bridges.begin(),sub.bridges.end());
    dst.cycles.insert(dst.cycles.end(),sub.cycles.begin(),sub.cycles.end());
}
const vector<Side>& catalogue_for(int mask,int loops){
    auto& out=catalogue[mask][loops];
    if(generated[mask][loops])return out;
    generated[mask][loops]=true;
    if(pop(mask)==1){
        if(!loops)out.emplace_back();
        return out;
    }
    auto add=[&](Side u){
        if(mask!=full)u.bridges.push_back(mask);
        sort(u.bridges.begin(),u.bridges.end());
        sort(u.cycles.begin(),u.cycles.end());
        assert(adjacent_find(u.bridges.begin(),u.bridges.end())==u.bridges.end());
        int edges=int(u.bridges.size());
        for(int id:u.cycles)edges+=rings[id].len();
        assert(edges==pop(mask)-2+(mask!=full)+3*loops);
        out.push_back(move(u));
    };
    for(int a=(mask-1)&mask;a;a=(a-1)&mask)if(a&(mask&-mask)){
        for(int l=0;l<=loops;l++)
            for(auto& x:catalogue_for(a,l))
                for(auto& y:catalogue_for(mask^a,loops-l)){
                    Side u=x;append(u,y);add(move(u));
                }
    }
    if(loops)for(int id:roots[mask]){
        Side u;u.cycles.push_back(id);
        const auto& parts=rings[id].parts;
        auto rec=[&](auto&& self,int i,int left)->void{
            if(i==int(parts.size())){
                if(!left)add(u);
                return;
            }
            for(int t=0;t<=left;t++)for(auto& x:catalogue_for(parts[i],t)){
                size_t kb=u.bridges.size(),kc=u.cycles.size();
                append(u,x);self(self,i+1,left-t);
                u.bridges.resize(kb);u.cycles.resize(kc);
            }
        };
        rec(rec,0,loops-1);
    }
    sort(out.begin(),out.end());
    for(size_t i=1;i<out.size();i++)assert(out[i-1]<out[i]);
    return out;
}
void generate(){
    initpairs();
    for(int i=0;i<64;i++)for(int j=0;j<4;j++)
        for(int t=pairs[i];t;t&=t-1)maskpowers[i][j]|=Height(j)<<(2*first(t));
    Masks p;enumerate(p,full);
    assert(rings.size()==4636);
    for(int k=0;k<=2;k++)catalogue_for(full,k);
    assert(catalogue[full][0].size()==945 && catalogue[full][1].size()==11070);
    assert(catalogue[full][2].size()==16920);
}

// A state is a complete normalized list of the original edge orders of a
// cycle, including its maximum as the last entry. No cyclic edge is pruned.
struct Chambers{
    int nc=0,cap[7][7]{},top=0,pivot=0;
    Box d{};
    vector<Box> out;
    bool forced()const{
        Rank mat;
        for(int i=0;i<nc;i++){
            if(d[i]==top&&i!=pivot){
                Row q{};q[i]++;q[pivot]--;mat.add(q,nc);
            }
            for(int j=0;j<i;j++)if(d[i]+d[j]-top==cap[i][j]){
                Row q{};q[i]++;q[j]++;q[pivot]--;mat.add(q,nc);
            }
        }
        return mat.rank==nc;
    }
    void rec(int i){
        if(i==nc){
            if(forced()){d[7]=Byte(top);out.push_back(d);}
            return;
        }
        assert(i<7);
        if(i==pivot){rec(i+1);return;}
        int limit=min(top-int(i<pivot),cap[pivot][i]);
        for(int j=0;j<i;j++)limit=min(limit,top+cap[i][j]-d[j]);
        for(int t=0;t<=limit;t++){
            bool useful=(t==top);
            for(int j=0;j<nc&&!useful;j++)if(j!=i){
                int want=cap[i][j]+top-t;
                useful=(j<i||j==pivot)?(d[j]==want):(want>=0&&want<=top);
            }
            if(!useful)continue;
            d[i]=Byte(t);rec(i+1);
        }
    }
    vector<Box> solve(const Bound& h,int limit){
        nc=h[0];int maxh=0,k=1;
        for(int i=1;i<nc;i++)for(int j=0;j<i;j++){
            int q=h[k++];
            cap[i][j]=cap[j][i]=q;
            if(q<100)maxh=max(maxh,q);
        }
        assert(maxh<=limit);
        for(top=0;top<=2*limit;top++)for(pivot=0;pivot<nc;pivot++){
            d[pivot]=Byte(top);rec(0);
        }
        return move(out);
    }
};

struct Option{
    Box d;
    Height h;
};
struct Local{
    int side;
    int choice[2]{};
};
using Group=map<Height,vector<Local>>;

using Projected=array<int,npairs>;
struct View{
    int extra;
    Bits seen;
    vector<Projected> rows;
    bool ok;
    View(int shift,Bits on,const Rank& a,Height h):extra(shift),seen(on),ok(true){
        // The all-leg length is an independent variable. It occurs at
        // every observed height-zero pair; do not fix its variation.
        int p=-1;
        Rank fullmat=a;
        for(int s=on;s;s&=s-1){
            int i=first(s);
            if(get(h,i))continue;
            if(p<0){p=i;continue;}
            Row v{};v[extra+i]++;v[extra+p]--;
            fullmat.add(v,extra+npairs);
        }
        if(p<0){ok=false;return;}
        for(int i=0;i<extra+npairs;i++)if(fullmat.rows[i][i]){
            if(i<extra)continue;
            Projected u{};
            copy_n(fullmat.rows[i].begin()+extra,npairs,u.begin());
            rows.push_back(u);
        }
        for(int i=0;i<extra;i++)if(!fullmat.rows[i][i])ok=false;
    }
};
// A relation is one homogeneous row in the 15 pair heights.
// Eliminate each independent cycle first; its edge orders must be
// determined by its visible pairs, or the cut cannot be extremal.
struct ProjectionStore{
    map<vector<Projected>,int> keys;
    vector<vector<Projected>> relations;
    int save(const Rank& eq){
        vector<Projected> val;
        for(int i=0;i<npairs;i++)if(eq.rows[i][i]){
            Projected v{};
            copy_n(eq.rows[i].begin(),npairs,v.begin());
            val.push_back(v);
        }
        auto [it,created]=keys.try_emplace(val,int(relations.size()));
        if(created)relations.push_back(move(val));
        return it->second;
    }
    bool match(const View& v,int i,int j)const{
        if(int(v.rows.size()+relations[i].size()+relations[j].size())<pop(v.seen)-1)
            return false;
        Rank mat;
        for(auto bank:{&v.rows,&relations[i],&relations[j]})for(auto& q:*bank){
            Row t{};copy(q.begin(),q.end(),t.begin());mat.add(t,npairs);
        }
        assert(mat.rank<pop(v.seen));
        return mat.rank==pop(v.seen)-1;
    }
    int project(int layer,const Local& u,Bits mask,const array<Bits,4>& level,
                const vector<vector<Option>>& choices,const Lab& data){
        auto& side=catalogue[full][layer][u.side];
        Rank mat;
        for(int s:side.bridges){
            int hit=mask&pairs[s]&level[data.h[s]];
            if(!hit)return -1;
            int p=first(hit);
            for(int b=hit&(hit-1);b;b&=b-1){
                Row e{};e[p]=1;e[first(b)]=-1;mat.add(e,npairs);
            }
        }
        for(int l=0;l<layer;l++){
            int id=side.cycles[l];
            auto& ring=rings[id];
            auto& val=choices[id][u.choice[l]].d;
            int k=ring.len(),mx=0,top=val[7],dim=k+npairs;
            while(mx<k && val[mx]!=top)mx++;
            assert(mx<k);
            Rank block;
            for(int i=mx+1;i<k;i++)if(val[i]==top){
                Row e{};e[i]=1;e[mx]=-1;block.add(e,dim);
            }
            for(auto [i,j,s]:ring.terms){
                int h=val[i]+val[j]-top;
                if(h<0)continue;
                int hit=mask&pairs[s]&level[h];
                for(int b=hit;b;b&=b-1){
                    Row e{};e[i]++;e[j]++;e[mx]--;e[k+first(b)]--;
                    block.add(e,dim);
                }
            }
            for(int i=0;i<k;i++)if(!block.rows[i][i])return -1;
            for(int i=k;i<dim;i++)if(block.rows[i][i]){
                Row e{};copy_n(block.rows[i].begin()+k,npairs,e.begin());
                mat.add(e,npairs);
            }
        }
        return save(mat);
    }
};
struct Pack{
    int lab,share;
    vector<int> ids;
};
struct Compacted{
    Height h;
    int layer;
    const vector<Local>* list;
    array<Bits,4> level{};
    vector<int> lab;
    map<Bits,vector<Pack>> cache;
    Compacted(Height h,int l,const vector<Local>& members):h(h),layer(l),list(&members){
        lab.assign(members.size(),-2);
        for(int p=0;p<npairs;p++)level[get(h,p)]|=1<<p;
    }
};
struct Intersection{
    Point c;
    View share;
};
struct Cached{
    vector<Intersection> faces;
    vector<View> lab;
};
struct Statistics{
    Z codes=0, incidence=0, compatible=0, slices=0, classes=0, lifted=0, rays=0;
};

struct Job{
    int E[6],ang[6][6],cap[15];
    Height target=0;
    Bits heat=0;
    int id;
    const Lab& data;
    vector<vector<Option>> choices;
    Group bank[3];
    Z ways[3]{},kept[3]{};
    Job(int p,const Lab& lab):id(p),data(lab){
        cin>>E[0];
        for(int i=1;i<6;i++)cin>>E[i];
        for(auto& row:ang)for(auto& x:row)cin>>x;
        assert(cin.good());
        assert(lab.w==ang[0][1]&&lab.a==E[0]&&lab.b==E[1]&&lab.h[full]==0);
        for(int i=0;i<npairs;i++){
            auto [j,k]=ends[i];
            cap[i]=E[j]+E[k]+ang[j][k];
            assert(0<=cap[i]&&cap[i]<=3);
            target|=Height(cap[i])<<(i*2);
            if(!j&&ang[j][k]==-E[k])heat|=1<<i;
        }
        marka=lab.a;markb=lab.b;w=lab.w;S=lab.S;
    }
    void options(){
        map<Bound,vector<Box>> mem;
        choices.resize(rings.size());
        for(int id=0;id<int(rings.size());id++){
            const Ring& r0=rings[id];
            Bound key;key.fill(100);key[0]=Byte(r0.len());
            for(auto [i,j,s]:r0.terms)key[1+j*(j-1)/2+i]=Byte(data.h[s]);
            auto [it,created]=mem.try_emplace(key);
            if(created)it->second=Chambers{}.solve(key,*max_element(cap,cap+npairs));
            for(auto& d:it->second){
                Height h=0;
                for(auto [i,j,s]:r0.terms){
                    int term=d[i]+d[j]-d[7];
                    assert(term<=data.h[s]);
                    if(term>0)h=join(h,maskpowers[s][term]);
                }
                choices[id].push_back({d,h});
            }
        }
    }
    bool possible(Height h)const{
        int num=0,sum=0;
        for(int i=2;i<6;i++){
            int q=max({0,get(h,offset(i,0))-marka,get(h,offset(i,1))-markb});
            sum+=q;num+=q==0;
        }
        return num>=2&&sum<=S;
    }
    void arms(){
        for(int k=0;k<=2;k++){
            int idx=0;
            for(const auto& entry:catalogue[full][k]){
                Height h=0;
                for(int s:entry.bridges)h=join(h,maskpowers[s][data.h[s]]);
                Local u{idx++};
                auto take=[&](Height v){
                    ways[k]++;
                    if(!possible(v))return;
                    kept[k]++;
                    bank[k][v].push_back(u);
                };
                if(!k){take(h);continue;}
                const auto& a=choices[entry.cycles[0]];
                for(int i=0;i<int(a.size());i++){
                    Height v=join(h,a[i].h);
                    u.choice[0]=i;
                    if(k==1){take(v);continue;}
                    const auto& b=choices[entry.cycles[1]];
                    for(int j=0;j<int(b.size());j++){
                        u.choice[1]=j;
                        take(join(v,b[j].h));
                    }
                }
            }
        }
    }
    bool connected(Bits mask)const{
        mask|=heat;
        for(int id=0;id<npairs;id++){
            auto [a,b]=ends[id];
            int goal=ang[a][b],reached=1<<a;
            for(int pass=0;pass<5&&!(reached>>b&1);pass++){
                int last=reached;
                for(int t=mask;t;t&=t-1){
                    auto [i,j]=ends[first(t)];
                    if(ang[i][j]>=goal && (reached&((1<<i)|(1<<j))))
                        reached|=(1<<i)|(1<<j);
                }
                if(last==reached)return false;
            }
            if(!(reached>>b&1))return false;
        }
        return true;
    }
    Rank angular(Bits tight)const{
        // Maximum-tree equal exchanges of the *actual* lab graph.
        // id=-2 represents the extra angular channel, -1 a thermal edge.
        struct Arc{int i,j,id,cost;};
        vector<Arc> edges;
        for(int p=0;p<npairs;p++){
            auto [i,j]=ends[p];
            if(tight>>p&1)edges.push_back({i,j,p,ang[i][j]});
            if(heat>>p&1)edges.push_back({i,j,-1,-E[j]});
        }
        edges.push_back({0,1,-2,w});
        stable_sort(edges.begin(),edges.end(),[](const Arc& a,const Arc& b){
            return a.cost>b.cost;
        });
        auto inc=[](Row& row,const Arc& x,int s){
            if(x.id==-2){row[6]+=s;return;}
            row[x.j]-=s;
            if(x.id==-1)return;
            row[x.i]-=s;row[7+x.id]+=s;
        };
        Rank mat;
        for(int i=0;i<6;i++)if(!E[i]){
            Row q{};q[i]=1;mat.add(q,7+npairs);
        }
        int comp[6],path[6][6]{},tree[5]{},len=0;
        iota(comp,comp+6,0);
        for(int k=0;k<int(edges.size());k++){
            const auto& x=edges[k];
            int a=comp[x.i],b=comp[x.j];
            if(a==b){
                int mask=path[x.i][x.j];
                bool tied=false;
                for(int s=mask;s;s&=s-1){
                    auto& y=edges[tree[first(s)]];
                    assert(y.cost>=x.cost);
                    if(y.cost!=x.cost)continue;
                    tied=true;
                    Row q{};inc(q,x,1);inc(q,y,-1);mat.add(q,7+npairs);
                }
                assert(tied);
            }else{
                assert(len<5);
                for(int i=0;i<6;i++)if(comp[i]==a)
                    for(int j=0;j<6;j++)if(comp[j]==b)
                        path[i][j]=path[j][i]=path[i][x.i]|path[x.j][j]|(1<<len);
                for(int i=0;i<6;i++)if(comp[i]==a)comp[i]=b;
                tree[len++]=k;
            }
        }
        assert(len==5);
        return mat;
    }
    Cached faces(Height h)const{
        Cached out;
        if(!possible(h))return out;
        for(int i=0;i<npairs;i++){
            auto [p,q]=ends[i];
            hh[p][q]=hh[q][p]=get(h,i);
        }
        assert(hh[1][0]<=marka+markb+w);
        for(int i=0;i<r;i++)lb[i]=max({0,hh[0][i+2]-marka,hh[1][i+2]-markb});
        if(!connected(equal(h,target)))return out;
        Bits tight=equal(h,target);
        out.lab.emplace_back(7,tight,angular(tight),h);
        if(!out.lab[0].ok)return out;
        set<Point> seen;
        for(int i=0;i<r;i++)if(!lb[i])for(int j=0;j<i;j++)if(!lb[j]){
            Poly poly(i,j);
            for(int k=0;k<int(poly.vs.size());){
                Point p=poly.lift(poly.vs[k]);V f{};
                Range face(p);
                if(face.cut(poly,f))poly.clip(f);
                else{
                    k++;
                    if(!seen.insert(p).second)continue;
                    if(!face.active())continue;
                    View view(4,face.used,face.basis,h);
                    if(view.ok)out.faces.push_back({p,move(view)});
                }
            }
        }
        return out;
    }
    ProjectionStore store;
    const vector<Pack>& packs(Compacted& g,Bits mask){
        auto [it,isnew]=g.cache.try_emplace(mask);
        if(!isnew)return it->second;
        map<pair<int,int>,vector<int>> classes;
        Bits tight=equal(g.h,target);
        for(int i=0;i<int(g.list->size());i++){
            auto& u=g.list->at(i);
            if(g.lab[i]==-2)
                g.lab[i]=store.project(g.layer,u,tight,g.level,choices,data);
            if(g.lab[i]<0)continue;
            int f=tight==mask?g.lab[i]:store.project(g.layer,u,mask,g.level,choices,data);
            if(f<0)continue;
            classes[{g.lab[i],f}].push_back(i);
        }
        auto& out=it->second;
        for(auto& [key,v]:classes)out.push_back({key.first,key.second,move(v)});
        return out;
    }
    // Recheck every returned record on the original graphs. Remove the
    // artificial full mask, expose all lengths separately and substitute
    // each winning pair directly. No projected row spaces in this check.
    void check_original(int l,int u,const Local& x,const Local& y,
                        const Point& c,Height h)const{
        struct Slot{int mask,power;Row row;};
        vector<Slot> terms;
        vector<Row> ties;
        int dim=0;
        auto fill_arm=[&](int layer,const Local& a){
            const auto& side=catalogue[full][layer][a.side];
            for(int s:side.bridges){
                Row q{};q[dim++]=1;
                terms.push_back({s,data.h[s],q});
            }
            for(int t=0;t<layer;t++){
                int z=side.cycles[t];
                const auto& cycle=rings[z];
                const Box& d=choices[z][a.choice[t]].d;
                int mx=int(max_element(d.begin(),d.begin()+cycle.len())-d.begin());
                assert(d[mx]==d[7]);
                for(int i=mx+1;i<cycle.len();i++)if(d[i]==d[mx]){
                    Row q{};q[dim+i]++;q[dim+mx]--;ties.push_back(q);
                }
                for(auto [i,j,s]:cycle.terms){
                    Row q{};q[dim+i]++;q[dim+j]++;q[dim+mx]--;
                    terms.push_back({s,d[i]+d[j]-d[mx],q});
                }
                dim+=cycle.len();
            }
        };
        fill_arm(l,x);fill_arm(u,y);
        assert(dim==8+3*(l+u));
        int values[npairs];
        // No finite winning height can be below zero. Use a negative
        // sentinel for a missing term, and explicitly reject its use.
        fill_n(values,npairs,-100);
        for(auto& t:terms)for(int b=pairs[t.mask];b;b&=b-1){
            int p=first(b);values[p]=max(values[p],t.power);
        }
        Bits tight=0;
        for(int p=0;p<npairs;p++){
            auto [i,j]=ends[p];
            assert(max(values[p],0)==get(h,p));
            assert(values[p]<=cap[p]);
            if(values[p]==cap[p])tight|=1<<p;
            hh[i][j]=hh[j][i]=values[p];
        }
        assert(connected(tight));
        auto verify=[&](const Rank& base,int shift,Bits seen){
            Rank mat;
            for(auto& q:ties)mat.add(q,dim+shift);
            const Row* sub[npairs]{};
            for(auto& t:terms)for(int b=seen&pairs[t.mask];b;b&=b-1){
                int p=first(b);
                if(t.power!=values[p])continue;
                if(!sub[p]){sub[p]=&t.row;continue;}
                Row q=t.row;for(int i=0;i<dim;i++)q[i]-=(*sub[p])[i];
                mat.add(q,dim+shift);
            }
            for(int b=seen;b;b&=b-1)assert(sub[first(b)]);
            for(int k=0;k<shift+npairs;k++)if(base.rows[k][k]){
                const Row& v=base.rows[k];
                Row q{};
                copy_n(v.begin(),shift,q.begin()+dim);
                for(int p=0;p<npairs;p++)if(v[shift+p]){
                    assert(sub[p]);
                    for(int j=0;j<dim;j++)q[j]+=v[shift+p]*(*sub[p])[j];
                }
                mat.add(q,dim+shift);
            }
            assert(mat.rank==dim+shift-1);
        };
        verify(angular(tight),7,tight);
        int zeros=0;
        for(int i=0;i<r;i++){
            lb[i]=max({0,hh[0][i+2]-marka,hh[1][i+2]-markb});
            assert(c[i]>=lb[i]*c[R]);
            if(!c[i])zeros|=1<<i;
        }
        assert(pop(zeros)>=2);
        Poly poly(first(zeros),first(zeros&(zeros-1)));
        Range face(c);V plane{};
        assert(!face.cut(poly,plane)&&face.active());
        verify(face.basis,r,face.used);
    }
    void emit(int l,int u,const Local& x,const Local& y,const Point& c,
              Bits f,Bits lab,Height h)const{
        check_original(l,u,x,y,c,h);
        cout<<"X "<<id<<' '<<l<<' '<<x.side<<' '<<y.side;
        for(int j=0;j<4;j++)cout<<' '<<c[j];
        cout<<' '<<c[R]<<' '<<f<<' '<<lab<<' '<<h;
        int sum=0;
        auto write=[&](int layer,const Local& a){
            auto& arm=catalogue[full][layer][a.side];
            for(int i=0;i<layer;i++){
                int tag=arm.cycles[i];
                const auto& d=choices[tag][a.choice[i]].d;
                for(int j=0;j<rings[tag].len();j++)cout<<' '<<int(d[j]);
                sum+=d[7];
            }
        };
        write(l,x);write(u,y);
        assert(w==1);
        cout<<' '<<(1+2*(marka+markb)+S+sum)<<'\n';
    }
    void run(int total){
        options();arms();
        map<Height,Cached> cache;
        vector<Compacted> groups[3];
        for(int k=0;k<=2;k++)for(auto& [v,x]:bank[k])
            groups[k].emplace_back(v,k,x);
        cout<<"P "<<id;
        for(int i=0;i<3;i++)cout<<' '<<ways[i]<<' '<<kept[i]<<' '<<bank[i].size();
        cout<<'\n';
        for(int k=0;k<=total/2;k++){
            int other=total-k;
            Statistics stat;
            for(auto& a:groups[k])for(auto& b:groups[other]){
                if(k==other&&a.h>b.h)continue;
                const bool same=&a==&b;
                stat.codes++;
                const Z an=a.list->size(),bn=b.list->size();
                Z mult=same?an*(an+1)/2:an*bn;
                stat.incidence+=mult;
                Height h=join(a.h,b.h);
                auto [it,fresh]=cache.try_emplace(h);
                auto& test=it->second;
                if(fresh)test=faces(h);
                if(test.faces.empty())continue;
                stat.compatible+=mult;
                const auto& lab=test.lab[0];
                Bits win1=equal(a.h,h),win2=equal(b.h,h);
                for(auto& face:test.faces){
                    stat.slices+=mult;
                    const View& f=face.share;
                    const auto& u=packs(a,f.seen&win1);
                    if(u.empty())continue;
                    const auto& v=packs(b,f.seen&win2);
                    for(int i=0;i<int(u.size());i++)for(int j=(same?i:0);j<int(v.size());j++){
                        const Pack& x=u[i];const Pack& y=v[j];
                        stat.classes++;
                        if(!store.match(f,x.share,y.share))continue;
                        stat.lifted++;
                        if(!store.match(lab,x.lab,y.lab))continue;
                        for(int p:x.ids)for(int q:y.ids){
                            if(same&&i==j&&p>q)continue;
                            stat.rays++;
                            emit(k,other,a.list->at(p),b.list->at(q),face.c,f.seen,lab.seen,h);
                        }
                    }
                }
            }
            cout<<"S "<<id<<' '<<k<<' '<<stat.codes<<' '<<stat.incidence<<' '
                <<stat.compatible<<' '<<stat.slices<<' '<<stat.classes<<' '
                <<stat.lifted<<' '<<stat.rays<<'\n';
            cerr<<"profile "<<id<<", split "<<k<<"+"<<other<<", "<<stat.incidence
                <<" pairs, "<<stat.classes<<" projections, "<<stat.lifted
                <<" share, "<<stat.rays<<" matches, "<<double(clock())/CLOCKS_PER_SEC<<"s\n";
        }
    }
};
void write_catalogue(){
    for(int i=0;i<int(rings.size());i++){
        cout<<"C "<<i;
        for(int p:rings[i].parts)cout<<' '<<p;
        cout<<'\n';
    }
    for(int k=0;k<=2;k++){
        int idx=0;
        for(auto& arm:catalogue[full][k]){
            cout<<"A "<<k<<' '<<idx++<<' '<<arm.bridges.size();
            for(int s:arm.bridges)cout<<' '<<s;
            for(int r0:arm.cycles)cout<<' '<<r0;
            cout<<'\n';
        }
    }
}
} // namespace six
int main(int argc,char** argv){
    ios::sync_with_stdio(false);cin.tie(nullptr);
    six::generate();
    if(argc==2&&string(argv[1])=="--catalogue"){six::write_catalogue();return 0;}
    int total=argc==1?2:stoi(argv[1]);
    assert(total>=0&&total<=2&&argc<=2);
    init();
    assert(n==6);
    for(int p=0;p<int(prof.size());p++){
        six::Job job(p,prof[p]);job.run(total);
    }
    assert(cout.good());
}

