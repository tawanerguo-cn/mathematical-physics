#pragma once
#include "theta6_linear.hpp"
#define FIBRE_LIBRARY
#include "fibre.cpp"
namespace th6 {
constexpr int NSLOT=15, SLOTBASE=4, FD=19;
using Contact=uint16_t;
using Signature=array<Contact,4>;
using Mlist=vector<Mat>;
using Rows=vector<Eq>;
inline void prepare_solver(){
    ::n=6;::r=4;::m=63;
    slots.resize(64);
    for(int l=0;l<64;l++)for(int j=1;j<6;j++)for(int i=0;i<j;i++)
        if((l>>i&1)&&(l>>j&1))slots[l].emplace_back(i,j);
    enum_forests(2,Forest{});
    assert(forests.size()==125);
}
inline void tie(Echelon& mat,int s,int firstcol,int dim){
    assert(s);
    for(int t=s&(s-1);t;t&=t-1){
        Eq q{};q[firstcol+low(s)]++;q[firstcol+low(t)]--;
        mat.add(q,dim);
    }
}
inline Rows extract(const Echelon& mat,int lo,int hi){
    Rows rows;
    for(int i=lo;i<hi;i++)if(mat.row[i][i]){
        Eq q{};
        copy(mat.row[i].begin()+lo,mat.row[i].begin()+hi,q.begin());
        rows.push_back(q);
    }
    return rows;
}
struct BridgeCatalog {
    // Lexicographic order of pure trees and of attachments at a fixed block.
    map<Mat,Mlist> outer;
    Mlist one[64];
    const Mlist& trees(int mask){
        auto& out=one[mask];
        if(!out.empty())return out;
        for(auto& v:Family::trees(mask)){
            if(mask==all)v.pop_back();
            sort(v.begin(),v.end());
            out.push_back(move(v));
        }
        sort(out.begin(),out.end());
        return out;
    }
    static Mat labels(const Block& block){
        Mat ls;
        for(auto& p:block.arms)for(int a:p)if(a)ls.push_back(a);
        sort(ls.begin(),ls.end());
        return ls;
    }
    const Mlist& sides(const Mat& ls){
        auto [it,made]=outer.try_emplace(ls);
        if(!made)return it->second;
        auto& out=it->second;
        int whole=accumulate(ls.begin(),ls.end(),0);
        int proxy=whole&-whole;
        int root=(all^whole)|proxy;
        for(auto& t:trees(root)){
            Mat mask;
            for(int m:t)if(m!=root)mask.push_back((m&proxy)?(m|whole):m);
            if(whole!=all)mask.push_back(whole);
            out.push_back(move(mask));
        }
        for(int u:ls)if(ones(u)>=2){
            Mlist newer;
            for(auto& x:out)for(auto& y:trees(u)){
                Mat m=x;m.insert(m.end(),y.begin(),y.end());newer.push_back(move(m));
            }
            out.swap(newer);
        }
        for(auto& m:out){
            sort(m.begin(),m.end());
            assert(m.size()+ls.size()==6);
        }
        sort(out.begin(),out.end());
        assert(adjacent_find(out.begin(),out.end())==out.end());
        return out;
    }
};
struct Exterior {
    int alpha,beta,angle,Q;
    array<int,4> c{};
    array<int,15> cap{};
    array<int,64> bound{};
    array<Contact,64> contact{};
    Exterior(const Family& f,const Linear& x){
        alpha=value(f.A,x);beta=value(f.B,x);angle=value(f.W,x);Q=value(f.QF,x);
        for(int j=0;j<4;j++)c[j]=value(f.c[j+2],x);
        assert(alpha+beta>0&&angle>0);
        for(int i=0;i<15;i++)cap[i]=minimum(f.exact[i],x);
        for(int i:cap)assert(i>=0&&i<50);
        for(int l=0;l<64;l++)if(ones(l)>=2){
            bound[l]=minimum(f.upper[l],x);
            for(auto [i,j]:slots[l])if(cap[slot(i,j)]==bound[l])
                contact[l]|=1<<slot(i,j);
            assert(contact[l]);
        }
        assert(bound[all]==0);
    }
    int total()const{return Q+accumulate(c.begin(),c.end(),0);}
    void install()const{
        ::a=alpha;::b=beta;::w=angle;::S=total();
    }
    bool active(int reached,Fibre& g)const{
        for(int j=1;j<6;j++)for(int i=0;i<j;i++){
            int r=slot(i,j);
            hh[i][j]=hh[j][i]=(reached>>r&1)?cap[r]:NEG;
        }
        Point p={c[0],c[1],c[2],c[3],0,1};
        return relations(g,p)&&bool(g.used&contact[all]);
    }
};
struct Member {
    Signature need{};
    int id;
    bool present(int selected)const{
        for(auto s:need)if(s&&!(selected&s))return false;
        return true;
    }
};
struct Group {
    Signature maxima;
    int reached;
    vector<Member> members;
    bool available(int selected)const{
        for(auto& e:members)if(e.present(selected))return true;
        return false;
    }
};
using Groups=vector<Group>;
inline Groups group(const Mlist& trees,const Exterior& h){
    Groups out;
    map<Signature,int> index;
    for(int j=0;j<int(trees.size());j++){
        const auto& masks=trees[j];
        Signature hi{},lo{};
        int a=0,b=0,covered=0;
        for(int x:masks){
            bool maximal=true,minimal=true;
            for(int y:masks)if(x!=y&&h.bound[x]==h.bound[y]){
                if((x&y)==x)maximal=false;
                if((x&y)==y)minimal=false;
            }
            if(maximal){hi.at(a++)=h.contact[x];covered|=h.contact[x];}
            if(minimal)lo.at(b++)=h.contact[x];
        }
        sort(hi.begin(),hi.end());
        auto [it,created]=index.try_emplace(hi,int(out.size()));
        if(created)out.push_back({hi,covered,{}});
        out[it->second].members.push_back({lo,j});
    }
    return out;
}
struct Pinned {
    bool good=false;
    Rows link;
};
struct Theta {
    int k=0,top=0,ref=0,reached=0;
    Mat highest;
    vector<pair<int,Contact>> tied;
    map<int,Pinned> done;
    Theta(const Tables& t,const VecD& d,const Exterior& u):k(t.size){
        for(auto x:t.us)top=max(top,t.value(x,d));
        for(auto x:t.us)if(t.value(x,d)==top)highest.push_back(x);
        ref=highest[0];
        for(auto [x,m]:t.fs){
            int h=t.value(x,d)-top;
            assert(h<=u.bound[m]);
            if(h==u.bound[m]){
                tied.emplace_back(x,u.contact[m]);reached|=u.contact[m];
            }
        }
    }
    const Pinned& eliminate(int active){
        active&=reached;
        auto [it,made]=done.try_emplace(active);
        Pinned& p=it->second;
        if(!made)return p;
        Echelon mat;
        for(int i=1;i<int(highest.size());i++)mat.add(Tables::diff(highest[i],ref),k+15);
        for(auto [term,subset]:tied)if(subset&active){
            int t=subset&active;
            Eq q=Tables::diff(term,ref);
            q[k+low(t)]--;
            mat.add(q,k+15);
            tie(mat,t,k,k+15);
        }
        for(int i=0;i<k;i++)if(!mat.row[i][i])return p;
        p.good=true;
        p.link=extract(mat,k,k+15);
        return p;
    }
};
struct Slice {
    int used=0;
    Rows rows;
    void init(const Exterior& u,int reached){
        Fibre f;
        if(!u.active(reached,f))return;
        used=f.used;
        assert(!(used&~reached));
        Echelon s;
        for(auto& x:f.eq)s.add(x,FD);
        tie(s,u.contact[all]&used,4,FD);
        rows=extract(s,0,FD);
    }
};
struct JoinStats {
    LL raw=0,maximal=0,joins=0,feasible=0,ranked=0,nonempty=0,hits=0;
};
struct Compare {
    Exterior u;
    BridgeCatalog& bc;
    JoinStats& stats;
    map<Mat,Groups> rights;
    Groups trees;
    unordered_map<int,Slice> views;
    Compare(const Family& f,const Linear& x,BridgeCatalog& assets,JoinStats& cnt)
      :u(f,x),bc(assets),stats(cnt),trees(group(bc.trees(all),u)){
        assert(bc.trees(all).size()==945);
        u.install();
    }
    const Slice& section(int edges){
        edges|=u.contact[all];
        auto [it,added]=views.try_emplace(edges);
        if(added)it->second.init(u,edges);
        return it->second;
    }
    bool test(const Slice& f,const Pinned& p,const Group& left,const Group& right){
        int target=4+ones(f.used)-1;
        int r=int(f.rows.size()+p.link.size());
        for(auto& a:{&left,&right})for(auto t:a->maxima)if(t)r+=ones(t&f.used)-1;
        if(r<target)return false;
        Echelon basis;
        for(auto& x:f.rows)basis.add(x,FD);
        for(auto& a:{&left,&right})for(auto t:a->maxima)if(t)tie(basis,t&f.used,4,FD);
        for(auto& t:p.link){
            Eq x{};
            copy(t.begin(),t.begin()+15,x.begin()+4);
            basis.add(x,FD);
        }
        assert(basis.rank<=target);
        return basis.rank==target;
    }
    template<class Emit>
    void visit(const Block& b,const Tables& table,const VecD& d,Emit emit){
        stats.raw++;
        Theta th(table,d,u);
        const auto& complete=section((1<<15)-1);
        if(!complete.used||!th.eliminate(complete.used).good)return;
        stats.maximal++;
        Mat mask=bc.labels(b);
        auto [it,made]=rights.try_emplace(mask);
        if(made)it->second=group(bc.sides(mask),u);
        bool hit=false;
        for(auto& y:it->second)for(auto& x:trees){
            stats.joins++;
            auto& f=section(th.reached|x.reached|y.reached);
            if(!f.used||!y.available(f.used)||!x.available(f.used))continue;
            stats.feasible++;
            auto& v=th.eliminate(f.used);
            if(!v.good)continue;
            stats.ranked++;
            if(!test(f,v,x,y))continue;
            stats.hits++;
            emit(x,y,f,th);
            hit=true;
        }
        stats.nonempty+=hit;
    }
};
} // namespace th6
