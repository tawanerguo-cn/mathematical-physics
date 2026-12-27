// Seven true final legs, two or three independent rings, §100.
// The entire measured labelling is expanded. No assumption about the order of
// either member of a measured real quark pair enters this test.
#include "ring7_rank.hpp"
namespace core7 {
using namespace ring7;
using Stats=array<Z,7>;
using Key7=array<int,15>; // k, number of bridges, sorted bridges, sorted cycle indices
using Small=array<int,4>;
struct Support {
    int k;
    vector<int> bridges,blocks;
};
vector<Support> family;
map<Small,int> cycle_table;
int cycle_number(Small u){
    int last=3;
    while(last&&u[last]==0)--last;
    assert(last>=1&&u[0]!=u[last]);
    if(u[0]>u[last])reverse(u.begin(),u.begin()+last+1);
    auto [it,create]=cycle_table.emplace(u,int(cycles.size()));
    if(create){
        Cycle f;
        for(int p=0;p<=last;p++)f.parts.push_back(u[p]);
        for(int i=0;i<=last;i++){
            int mask=0;
            for(int j=i;j<=last;j++){
                assert(u[j] && !(mask&u[j]));
                mask|=u[j];
                if(mask&(mask-1))f.terms.push_back({i,j+1,mask});
            }
        }
        assert(f.terms.size()>=2);
        cycles.push_back(move(f));
    }
    return it->second;
}
int trans[5040][128];
void input(){
    int count;
    cin>>n>>count;
    assert(n==7&&count>0);
    m=127;r=5;
    slots.resize(128);
    for(int h=1;h<=m;h++)for(int i=0;i<n;i++)if(h>>i&1)
        for(int j=0;j<i;j++)if(h>>j&1)slots[h].emplace_back(i,j);
    enum_forests(2,Forest{});
    assert(forests.size()==1296);
    inputs.resize(count);
    for(auto& p:inputs)for(auto& row:p)for(int& x:row)cin>>x;
    Word pi={0,1,2,3,4,5,6};int next=0;
    do{
        int* out=trans[next++];
        for(int h=1;h<=m;h++)
            out[h]=out[h&(h-1)]|(1<<pi[__builtin_ctz(h)]);
    }while(next_permutation(pi.begin(),pi.end()));
    assert(next==5040);
    int rows;cin>>rows;
    map<Key7,int> seen;
    // Two sides can be combined since all cycle-matroid blocks are distinct.
    for(int rr=0;rr<rows;rr++){
        int tag,k,nb,nc;
        cin>>tag>>k>>nb;
        vector<int> v(nb);for(int& a:v)cin>>a;
        cin>>nc;assert(nc==k-5&&nc>=0&&nc<=3&&nb+nc<=13);
        vector<Small> cs(nc);
        for(auto& row:cs){
            int len;cin>>len;assert(len>=2&&len<=4);
            for(int j=0;j<len;j++)cin>>row[j];
        }
        vector<int> ids;
        for(auto& perm:trans){
            Key7 t{};
            t[0]=k;t[1]=nb;
            for(int b=0;b<nb;b++)t[2+b]=perm[v[b]];
            for(int i=0;i<nc;i++){
                Small y{};
                for(int j=0;j<4;j++)y[j]=perm[cs[i][j]];
                t[2+nb+i]=cycle_number(y);
            }
            sort(t.begin()+2,t.begin()+2+nb);
            sort(t.begin()+2+nb,t.begin()+2+nb+nc);
            auto [a,created]=seen.emplace(t,int(family.size()));
            if(created){
                Support s{k,{},{}};
                s.bridges.assign(t.begin()+2,t.begin()+2+nb);
                s.bridges.push_back(m);
                s.blocks.assign(t.begin()+2+nb,t.begin()+2+nb+nc);
                family.push_back(move(s));
            }
            ids.push_back(a->second);
        }
        sort(ids.begin(),ids.end());
        ids.erase(unique(ids.begin(),ids.end()),ids.end());
        assert(5040%ids.size()==0);
        cout<<"C "<<tag<<" "<<k<<" "<<ids.size()<<" "<<ids[0]<<'\n';
    }
    assert(cin.good());
    string term;assert(!(cin>>term));
    cout<<"G "<<family.size()<<" "<<cycles.size()<<'\n';
    cerr<<"seven: "<<family.size()<<" labelled supports, "<<cycles.size()<<" ordered rings\n";
}

struct Choice {
    Height h{};
    Order d{};
    int rel=0;
};
struct Local {
    Set contact=0;
    vector<Choice> choices;
    // The union of every internally full-rank face gives an upper bound
    // on how many relations any single assignment can impose.
    int joined=-1;
};
vector<Local> opts;

// A second enumeration does not use the monotonicity of the two arms.
// Only the upper bound on M, the original inequalities and internal rank enter.
bool loose=false;
map<Bounds,vector<Order>> complete;
const vector<Order>& unrestricted(const Cycle& f,const Lab& q){
    Bounds key;key.fill(100);key[0]=Byte(f.k());
    for(auto [i,j,l]:f.terms)key[1+j*(j-1)/2+i]=Byte(q.val[l]);
    auto [it,created]=complete.try_emplace(key);
    if(!created)return it->second;
    Chamber c;c.k=f.k();
    int u=1;
    for(int i=0;i<c.k;i++)for(int j=0;j<i;j++){
        int limit=key[u++];
        c.lim[i][j]=c.lim[j][i]=limit;
        if(limit<100)c.hi=max(c.hi,limit);
    }
    auto fill=[&](auto&& self,int i)->void{
        if(i==c.k){
            if(c.locked()){
                c.v[Size]=Byte(c.top);
                it->second.push_back(c.v);
            }
            return;
        }
        assert(i<Size);
        if(i==c.cut){self(self,i+1);return;}
        int hi=min(c.top-int(i<c.cut),c.lim[i][c.cut]);
        for(int j=0;j<i;j++)hi=min(hi,c.top+c.lim[i][j]-c.v[j]);
        for(int v=0;v<=hi;v++){
            c.v[i]=Byte(v);
            self(self,i+1);
        }
    };
    for(c.top=0;c.top<=2*c.hi;c.top++)for(c.cut=0;c.cut<c.k;c.cut++){
        c.v[c.cut]=Byte(c.top);fill(fill,0);
    }
    return it->second;
}
void make(const Lab& lab){
    opts.clear();opts.resize(cycles.size());
    for(int id=0;id<int(cycles.size());id++){
        auto& f=cycles[id];auto& here=opts[id];
        Exact total;
        for(auto& d:(loose?unrestricted(f,lab):lookup(f,lab))){
            Height h{};
            for(auto [i,j,l]:f.terms)paint(h,l,d[i]+d[j]-d[Size]);
            if(__builtin_popcount(possible(h))<2)continue;
            Exact eq;
            assert(project(f,d,lab_slots,eq));
            int ref=lab_id(eq);
            for(auto& u:allsp.eq[ref])total.add(u,nl);
            here.choices.push_back({h,d,ref});
            here.contact|=tight(h);
        }
        here.joined=lab_id(total);
    }
}

inline void append(Exact& mat,int ref){
    for(auto& row:allsp.eq[ref])mat.add(row,nl);
}
bool check_lab(const Net& net,const Exact& mat){
    int loc[24]{};
    for(int j=0;j<nl;j++)loc[j]=net.col[j];
    Exact eq=base;
    add_heat(eq,loc,net.dim);
    for(int i=0;i<nl;i++)if(mat.rows[i][i]){
        const auto& d=mat.rows[i];
        Rvec u{};
        for(int j=i;j<nl;j++)if(d[j]){
            assert(loc[j]>=n&&loc[j]<net.dim&&abs(d[j])<1000000);
            u[one[j]]+=d[j];u[two[j]]+=d[j];u[loc[j]]+=d[j];
        }
        eq.add(u,net.dim);
    }
    assert(eq.rank<net.dim);
    return eq.rank==net.dim-1;
}
bool check_share(const Support& g,const Lab& lab,const Choice* const* x,
                 const Height& h,const Fibre& f){
    Contacts active{};
    for(Set t=f.used;t;t&=t-1){
        int q=__builtin_ctz(t);
        active.at[h[q]]|=1u<<q;
    }
    Exact mat;
    for(int l:g.bridges){
        Set s=active.slots(l,lab.val[l]);
        if(!s)return false;
        add_ties(mat,s);
    }
    for(int i=0;i<int(g.blocks.size());i++)
        if(!project(cycles[g.blocks[i]],x[i]->d,active,mat))return false;
    Exact eq;
    for(auto& row:f.eq)eq.add(row,r+nl);
    for(int i=0;i<nl;i++)if(mat.rows[i][i]){
        Rvec u{};
        for(int j=i;j<nl;j++)if(mat.rows[i][j]){
            assert(f.used>>j&1);
            u[r+j]=mat.rows[i][j];
        }
        eq.add(u,r+nl);
    }
    int want=r+__builtin_popcount(f.used)-1;
    assert(eq.rank<=want);
    return eq.rank==want;
}

// Independent rank in the five original share and all physical length columns.
// Every copy of a bridge and the extra full-mask column are left free.
int direct_rank(const Support& g,const Lab& lab,const Choice* const* x,
                const Height& h,const Fibre& f){
    struct Term{int mask,score;Rvec u;};
    vector<Term> terms;
    vector<Rvec> rows;
    int dim=r;
    for(int l:g.bridges){
        Rvec t{};t[dim++]=1;terms.push_back({l,lab.val[l],t});
    }
    for(int k=0;k<int(g.blocks.size());k++){
        const auto& d=x[k]->d;
        const auto& c=cycles[g.blocks[k]];
        int mx=max_element(d.begin(),d.begin()+c.k())-d.begin();
        assert(d[mx]==d[Size]);
        for(int i=mx+1;i<c.k();i++)if(d[i]==d[mx]){
            Rvec t{};t[dim+i]++;t[dim+mx]--;rows.push_back(t);
        }
        for(auto [i,j,l]:c.terms){
            Rvec t{};t[dim+i]++;t[dim+j]++;t[dim+mx]--;
            terms.push_back({l,d[i]+d[j]-d[mx],t});
        }
        dim+=c.k();
    }
    assert(dim==r+11+3*(g.k-5)&&dim<=K);
    int rep[21];fill_n(rep,21,-1);
    for(int i=0;i<int(terms.size());i++){
        const auto& t=terms[i];
        for(Set p=pairs_of[t.mask]&f.used;p;p&=p-1){
            int j=__builtin_ctz(p);
            assert(t.score<=h[j]);
            if(t.score<h[j])continue;
            if(rep[j]<0){rep[j]=i;continue;}
            Rvec v=t.u;
            for(int l=r;l<dim;l++)v[l]-=terms[rep[j]].u[l];
            rows.push_back(v);
        }
    }
    for(auto& eq:f.eq){
        Rvec u{};
        copy_n(eq.begin(),r,u.begin());
        for(int j=0;j<nl;j++)if(eq[r+j]){
            assert(rep[j]>=0&&abs(eq[r+j])<1000000);
            for(int i=r;i<dim;i++)u[i]+=eq[r+j]*terms[rep[j]].u[i];
        }
        rows.push_back(u);
    }
    Exact a0;
    for(auto& row:rows)a0.add(row,dim);
    assert(a0.rank<dim);
    return dim-a0.rank;
}

struct Scan {
    map<pair<int,int>,Z> nullity;
    const Lab& lab;
    int pid;
    Stats block[4]{};
    unordered_map<Set,Net> nets;
    unordered_map<Height,vector<Fibre>,Hash> fcache;
    const Net& net(Set s){
        auto [it,new0]=nets.try_emplace(s);
        if(new0)it->second=network(s);
        return it->second;
    }
    void go(int gi){
        const Support& g=family[gi];
        auto& q=block[g.k-5];
        q[0]++;
        Height init{};Set raw=0;
        for(int mask:g.bridges){
            paint(init,mask,lab.val[mask]);
            raw|=minima[mask];
        }
        if(__builtin_popcount(possible(init))<2)return;
        for(int c:g.blocks){
            if(opts[c].choices.empty())return;
            raw|=opts[c].contact;
        }
        const auto& wide=net(raw);
        if(!wide.dim)return;
        q[1]++;
        Exact edges;
        for(int l:g.bridges)add_ties(edges,minima[l]);
        Exact coarse=edges;
        for(int c:g.blocks)append(coarse,opts[c].joined);
        if(!loose&&!check_lab(wide,coarse))return;
        q[2]++;
        const Choice* selected[3]{};
        auto visit=[&](auto&& self,int at,const Height& h)->void{
            if(at<int(g.blocks.size())){
                int idx=g.blocks[at];
                assert(at<3);
                for(auto& t:opts[idx].choices){
                    Height y=join(h,t.h);
                    if(__builtin_popcount(possible(y))<2)continue;
                    selected[at]=&t;
                    self(self,at+1,y);
                }
                return;
            }
            q[3]++;
            const auto& here=net(tight(h));
            if(!here.dim)return;
            Exact real=edges;
            for(int j=0;j<at;j++)append(real,selected[j]->rel);
            if(!check_lab(here,real))return;
            q[4]++;
            auto [it,newh]=fcache.try_emplace(h);
            if(newh){
                load(h);
                if(prefilter())it->second=fibre();
            }
            for(auto& f:it->second){
                q[5]++;
                bool ok=check_share(g,lab,selected,h,f);
                int corank=direct_rank(g,lab,selected,h,f);
                assert(ok==(corank==1));
                nullity[{g.k,corank}]++;
                if(!ok)continue;
                ++q[6];
                if(g.k>6){
                    cout<<"X "<<pid<<" "<<gi<<" "<<g.k;
                    for(int i=0;i<at;i++){
                        cout<<" "<<g.blocks[i];
                        for(int v:selected[i]->d)cout<<" "<<v;
                    }
                    for(int p:f.p)cout<<" "<<p;
                    cout<<"\n";
                }
            }
        };
        visit(visit,0,init);
    }
};
void run(){
    input();
    Stats totals[4]{};
    for(int j=0;j<int(inputs.size());j++){
        auto& entry=inputs[j];
        for(int i=0;i<n;i++){
            e[i]=entry[0][i];
            for(int k=0;k<n;k++)z[i][k]=entry[i+1][k];
        }
        Lab lab;
        cout<<"F "<<j<<" "<<lab.val[m]<<"\n";
        if(lab.val[m])continue;
        init_profile(lab);
        make(lab);
        Scan test{{},lab,j};
        for(int gi=0;gi<int(family.size());gi++)test.go(gi);
        for(int g=0;g<4;g++){
            cout<<"T "<<j<<" "<<(5+g);
            for(int k=0;k<7;k++){
                auto val=test.block[g][k];
                totals[g][k]+=val;
                cout<<" "<<val;
            }
            cout<<"\n";
        }
        for(auto [type,number]:test.nullity)
            cout<<"R "<<j<<" "<<type.first<<" "<<type.second<<" "<<number<<"\n";
        if(j%16==0)cerr<<"profile "<<j<<", "<<double(clock())/CLOCKS_PER_SEC<<"s; lab "
           <<totals[2][4]+totals[3][4]<<", matched "<<totals[2][6]+totals[3][6]<<"\n";
    }
    for(int g=0;g<4;g++){
        cout<<"B "<<(5+g);
        for(auto v:totals[g])cout<<" "<<v;
        cout<<"\n";
    }
    assert(cout.good());
}
} // namespace core7
int main(int argc,char** argv){
    if(argc>1){assert(argc==2&&string(argv[1])=="--loose");core7::loose=true;}
    ios::sync_with_stdio(false);
    cin.tie(nullptr);
    core7::run();
}
