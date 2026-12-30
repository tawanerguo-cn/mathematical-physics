#pragma once
#include "ring7_model.hpp"
// Eliminate the internal exponents of a side against independent pair slots.
// The slots are formal variations of h_ij, not extra propagators.
namespace ring7 {
using Relations=vector<Rvec>;
constexpr int Levels=10;
struct Contacts {
    Set at[Levels]{};
    Set slots(int mask,int order) const{
        return (order>=0&&order<Levels)?(pairs_of[mask]&at[order]):0;
    }
};
Contacts lab_slots;
int nodes[24],exdim=0;
Exact base;
vector<int> by_level;
int target=0;
void add_ties(Exact& mat,Set s){
    assert(s);
    int j=__builtin_ctz(s);
    for(s&=s-1;s;s&=s-1){
        Rvec v{};v[j]=1;v[__builtin_ctz(s)]=-1;
        mat.add(v,nl);
    }
}
bool project(const Cycle& c,const Order& d,const Contacts& ct,Exact& mat){
    int k=c.k(),p=0;
    while(p<k&&d[p]!=d[Size])p++;
    assert(p<k&&k+nl<=K);
    Exact internal;
    for(int i=p+1;i<k;i++)if(d[i]==d[p]){
        Rvec x{};
        x[i]++;x[p]--;
        internal.add(x,k+nl);
    }
    for(auto [i,j,u]:c.terms){
        auto s=ct.slots(u,d[i]+d[j]-d[p]);
        if(!s)continue;
        int pos=__builtin_ctz(s);
        Rvec v{};
        v[i]++;v[j]++;v[p]--;v[k+pos]--;
        internal.add(v,k+nl);
        if(s&(s-1))add_ties(mat,s);
    }
    for(int i=0;i<k;i++)if(!internal.rows[i][i])return false;
    for(int i=k;i<k+nl;i++)if(internal.rows[i][i]){
        Rvec v{};
        for(int j=k;j<k+nl;j++)v[j-k]=internal.rows[i][j];
        mat.add(v,nl);
    }
    return true;
}
bool attach(Exact& mat,const Side& side,const Contacts& ct,const Lab& lab){
    for(int l:side.bridges){
        Set s=ct.slots(l,lab.val[l]);
        if(!s)return false;
        if(s&(s-1))add_ties(mat,s);
    }
    return true;
}
void normalize(Rvec& row,int from,int dim){
    int g=0;
    for(int j=from;j<dim;j++)g=gcd(g,row[j]);
    assert(g);
    if(row[from]<0)g=-g;
    if(g!=1)for(int j=from;j<dim;j++)row[j]/=g;
}
struct Spaces {
    unordered_map<vector<int>,int,Hash> keys;
    vector<Relations> eq;
    int get(Exact& mat,int dim){
        // Exact reduced form. All rows with the same key have the same span.
        vector<int> key;
        for(int p=dim-1;p>=0;p--)if(mat.rows[p][p]){
            Rvec& y=mat.rows[p];
            normalize(y,p,dim);
            for(int i=0;i<p;i++)if(mat.rows[i][p]){
                Rvec& x=mat.rows[i];
                int g=gcd(x[p],y[p]),aa=y[p]/g,bb=x[p]/g;
                for(int j=i;j<dim;j++){
                    Z val=Z(aa)*x[j]-Z(bb)*y[j];
                    assert(abs(val)<1000000000);
                    x[j]=int(val);
                }
                normalize(x,i,dim);
            }
            for(int i=p;i<dim;i++)if(y[i]){
                key.push_back(i);key.push_back(y[i]);
            }
            key.push_back(-1);
        }
        auto [it,created]=keys.try_emplace(move(key),int(eq.size()));
        if(created){
            Relations rows;
            for(int p=0;p<dim;p++)if(mat.rows[p][p])rows.push_back(mat.rows[p]);
            assert(int(rows.size())==mat.rank);
            eq.push_back(move(rows));
        }
        return it->second;
    }
};
Spaces allsp,external;
vector<int> projected;
void init_profile(const Lab& lab){
    setup(lab);
    assert(lab.val[m]==0);
    lab_slots=Contacts{};
    base=Exact{};
    map<int,int> level;
    by_level.clear();
    exdim=n;
    for(int k=0;k<nl;k++){
        int i=one[k],j=two[k];
        assert(cap[k]>=0&&cap[k]<Levels);
        lab_slots.at[cap[k]]|=1u<<k;
        int cluster=1<<i;
        for(int l=0;l<n;l++)if(i!=l&&z[i][l]>=z[i][j])cluster|=1<<l;
        if(!level.count(cluster))level[cluster]=exdim++;
        nodes[k]=level.at(cluster);
        by_level.push_back(k);
    }
    sort(by_level.begin(),by_level.end(),[](int i,int j){
        return z[one[i]][two[i]]>z[one[j]][two[j]];
    });
    target=lab.S-2*accumulate(e+2,e+n,0)+lab.w;
    for(int i=0;i<n;i++){
        if(!e[i]){Rvec v{};v[i]++;base.add(v,n);}
    }
    allsp=Spaces{};external=Spaces{};projected.clear();
}
inline void add_heat(Exact& mat,const int *col,int dim){
    for(Set t=thermal;t;t&=t-1){
        int k=__builtin_ctz(t);
        Rvec v{};
        v[two[k]]++;v[col[k]]++;
        mat.add(v,dim);
    }
}
void substitute(Exact& mat,const Relations& rows,const int *col,int dim){
    for(auto& x:rows){
        Rvec out{};
        for(int i=0;i<nl;i++)if(x[i]){
            assert(n<=col[i]&&col[i]<dim&&abs(x[i])<1000000);
            out[one[i]]+=x[i];out[two[i]]+=x[i];out[col[i]]+=x[i];
        }
        mat.add(out,dim);
    }
}
int lab_id(Exact& mat){
    int u=allsp.get(mat,nl);
    if(u==int(projected.size())){
        Exact basis=base;
        add_heat(basis,nodes,exdim);
        substitute(basis,allsp.eq[u],nodes,exdim);
        projected.push_back(external.get(basis,exdim));
    }
    return u;
}
bool fills(int x,int y){
    auto& u=external.eq[x];auto& v=external.eq[y];
    if(int(u.size()+v.size())<exdim-1)return false;
    Exact mat;
    for(auto& row:u)mat.add(row,exdim);
    for(auto& row:v)mat.add(row,exdim);
    assert(mat.rank<exdim);
    return mat.rank==exdim-1;
}
// A non-tree edge and every equal-weight edge of its fundamental cycle
// have equal first variations. These classes may split one dendrogram node.
struct Net {
    int dim=0;
    array<Byte,24> col{};
};
struct Classes {
    int id[24];
    Classes(){iota(id,id+24,0);}
    int root(int j){return id[j]==j?j:(id[j]=root(id[j]));}
    void merge(int x,int y){id[root(x)]=root(y);}
};
Net network(Set s){
    s|=thermal;
    UF u;
    int cnt=0,total=0;
    Set path[N][N]{};
    Classes group;
    for(int k:by_level)if(s>>k&1){
        int i=one[k],j=two[k],x=u.find(i),y=u.find(j),weight=z[i][j];
        if(x==y){
            for(Set v=path[i][j];v;v&=v-1){
                int t=__builtin_ctz(v);
                if(weight==z[one[t]][two[t]])group.merge(k,t);
            }
        }else{
            for(int l=0;l<n;l++)if(u.find(l)==x)
                for(int q=0;q<n;q++)if(u.find(q)==y)
                    path[l][q]=path[q][l]=path[l][i]|path[j][q]|(1u<<k);
            u.link(i,j);cnt++;total+=weight;
        }
    }
    Net out{};
    if(cnt!=n-1||total!=target)return out;
    // Adjoin the dummy edge at lambda_12. It must not supply connectivity.
    for(Set v=path[0][1];v;v&=v-1){
        int t=__builtin_ctz(v);
        if(z[one[t]][two[t]]==w)group.merge(pair_id(0,1),t);
    }
    s|=1u<<pair_id(0,1);
    int pos[24]{};
    out.dim=n;
    for(;s;s&=s-1){
        int k=__builtin_ctz(s),p=group.root(k);
        if(!pos[p])pos[p]=out.dim++;
        out.col[k]=Byte(pos[p]);
    }
    assert(exdim<=out.dim&&out.dim<=2*n-1);
    return out;
}
bool lab_rank(const Net& net,int x,int y){
    if(net.dim==exdim)return true; // caller already checked the coarser nodes
    int loc[24]{};
    for(int i=0;i<nl;i++)loc[i]=net.col[i];
    Exact mat=base;
    add_heat(mat,loc,net.dim);
    substitute(mat,allsp.eq[x],loc,net.dim);
    substitute(mat,allsp.eq[y],loc,net.dim);
    assert(mat.rank<net.dim);
    return mat.rank==net.dim-1;
}
struct Record {
    int id;
    Order d;
};
struct Group {
    Height h;
    int id,ext,zeros;
    Set edges;
    vector<Record> records;
};
struct Bundle {
    unordered_map<Height,vector<int>,Hash> seen;
    vector<Group> rows;
    void put(const Height& h,int id,Record x){
        auto& g=seen[h];
        for(int i:g)if(rows[i].id==id){rows[i].records.push_back(x);return;}
        g.push_back(int(rows.size()));
        rows.push_back({h,id,projected[id],possible(h),tight(h),{x}});
    }
};
void make_banks(const Lab& q,Bundle& trees,Bundle& rings,Z& cases,Z& options){
    Exact star;
    add_ties(star,minima[m]);
    for(int j=0;j<int(lefts.size());j++){
        Height h=bridge_heights(lefts[j],q);
        if(__builtin_popcount(possible(h))<2)continue;
        Exact mat=star;
        assert(attach(mat,lefts[j],lab_slots,q));
        trees.put(h,lab_id(mat),{j,{}});
    }
    vector<Height> plain;
    plain.reserve(rights.size());
    for(auto& arm:rights)plain.push_back(bridge_heights(arm,q));
    for(int c=0;c<int(cycles.size());c++)for(auto& d:lookup(cycles[c],q)){
        options++;cases+=sides_for[c].size();
        Height ring{};
        for(auto [i,j,l]:cycles[c].terms)paint(ring,l,d[i]+d[j]-d[Size]);
        if(__builtin_popcount(possible(ring))<2)continue;
        Exact tmp=star;
        assert(project(cycles[c],d,lab_slots,tmp));
        for(int j:sides_for[c]){
            Height h=join(ring,plain[j]);
            if(__builtin_popcount(possible(h))<2)continue;
            Exact mat=tmp;
            assert(attach(mat,rights[j],lab_slots,q));
            rings.put(h,lab_id(mat),{j,d});
        }
    }
}
} // namespace ring7
