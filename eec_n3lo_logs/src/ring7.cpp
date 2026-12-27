// Six or seven labelled legs, one rooted binary tree against a genuine one-loop block.
// One result file per profile. All output uses integer indices or literal masks.
#include "ring7_rank.hpp"
namespace ring7 {
struct Option {
    int id,top,serial=-1;
    vector<int> members;
};
struct Output {
    ofstream dest;
    int groups=0;
    map<vector<int>,int> codes;
    Output(const string& name):dest(name){assert(dest.good());}
    int code(const Record& record,bool loop){
        vector<int> form;
        auto& side=loop?rights[record.id]:lefts[record.id];
        form.push_back(int(side.bridges.size()));
        form.insert(form.end(),side.bridges.begin(),side.bridges.end());
        if(loop){
            auto& c=cycles[side.cycle];
            form.push_back(c.k());
            form.insert(form.end(),c.parts.begin(),c.parts.end());
            for(int i=0;i<c.k();i++)form.push_back(record.d[i]);
        }
        auto [it,fresh]=codes.try_emplace(form,int(codes.size()));
        if(fresh){
            dest<<(loop?"R ":"L ")<<it->second;
            for(int x:form)dest<<" "<<x;
            dest<<"\n";
        }
        return it->second;
    }
    void write_set(Option& option,const Group& g,bool loop){
        if(option.serial!=-1)return;
        option.serial=groups++;
        vector<int> ids;
        for(auto i:option.members)ids.push_back(code(g.records[i],loop));
        dest<<"B "<<option.serial;
        for(int i:ids)dest<<" "<<i;
        dest<<"\n";
    }
    void emit(const Group& x,const Group& y,Option& u,Option& v,const Point& pt){
        write_set(u,x,false);
        write_set(v,y,true);
        dest<<"X "<<u.serial<<" "<<v.serial<<" "<<v.top;
        for(int i:pt)dest<<" "<<i;
        dest<<"\n";
    }
};
Spaces fs;
struct Slices {
    bool loop;
    map<pair<int,Set>,vector<Option>> options;
    explicit Slices(bool flag):loop(flag){}
    vector<Option>& get(int idx,const Group& g,Set used,const Lab& lab){
        auto [it,create]=options.try_emplace({idx,used});
        auto& out=it->second;
        if(!create)return out;
        Contacts ct;
        for(Set v=used;v;v&=v-1){
            int k=__builtin_ctz(v);
            ct.at[g.h[k]]|=1u<<k;
        }
        map<pair<int,int>,int> sets;
        for(int i=0;i<int(g.records.size());i++){
            const auto& item=g.records[i];
            const auto& arm=loop?rights[item.id]:lefts[item.id];
            Exact mat;
            if(!attach(mat,arm,ct,lab))continue;
            if(loop&&!project(cycles[arm.cycle],item.d,ct,mat))continue;
            int id=fs.get(mat,nl),top=item.d[Size];
            auto [pos,fresh]=sets.try_emplace({id,top},int(out.size()));
            if(fresh)out.push_back({id,top,-1,{}});
            out[pos->second].members.push_back(i);
        }
        return out;
    }
};
struct Section {
    Fibre f;
    Set star;
};
vector<Section> fractions(const Height& h){
    load(h);
    vector<Section> sections;
    if(!prefilter())return sections;
    Set zero=0;
    for(int i=0;i<nl;i++)if(!h[i])zero|=1u<<i;
    for(auto& g:fibre()){
        Set active=g.used&zero;
        if(active)sections.push_back({move(g),active});
    }
    return sections;
}
bool rank_f(const Section& f,int x,int y){
    int want=r+__builtin_popcount(f.f.used)-1;
    const auto& left=fs.eq[x];
    const auto& right=fs.eq[y];
    if(int(f.f.eq.size()+left.size()+right.size())+__builtin_popcount(f.star)-1<want)return false;
    int dim=r+nl;
    Exact mat;
    for(auto& row:f.f.eq)mat.add(row,dim);
    int first=__builtin_ctz(f.star);
    for(Set t=f.star&(f.star-1);t;t&=t-1){
        Rvec v{};
        v[r+first]++;v[r+__builtin_ctz(t)]--;
        mat.add(v,dim);
    }
    for(auto side:{&left,&right})for(auto& row:*side){
        Rvec v{};
        for(int i=0;i<nl;i++)if(row[i]){
            assert((f.f.used>>i)&1);
            v[r+i]=row[i];
        }
        mat.add(v,dim);
    }
    assert(mat.rank<=want);
    return mat.rank==want;
}
void solve_profile(int p,const string& path){
    assert(p>=0&&p<int(inputs.size()));
    auto& data=inputs[p];
    for(int i=0;i<n;i++){
        e[i]=data[0][i];
        for(int j=0;j<n;j++)z[i][j]=data[i+1][j];
    }
    Lab q;
    Output out(path);
    const auto now=clock();
    out.dest<<"P "<<n<<" "<<p<<" "<<q.a<<" "<<q.b<<" "<<q.w<<" "<<q.S<<" "<<q.val[m]<<"\n";
    if(q.val[m]){
        out.dest<<"E\n";
        out.dest.close();assert(out.dest.good());
        return;
    }
    init_profile(q);
    fs=Spaces{};
    Bundle trees,rings;
    Z arms=0,orders=0;
    make_banks(q,trees,rings,arms,orders);
    vector<vector<int>> by_ext(external.eq.size()),partners(external.eq.size());
    for(int i=0;i<int(trees.rows.size());i++)by_ext[trees.rows[i].ext].push_back(i);
    for(int i=0;i<int(by_ext.size());i++)if(!by_ext[i].empty())
        for(int j=0;j<int(by_ext.size());j++)if(fills(i,j))
            partners[j].insert(partners[j].end(),by_ext[i].begin(),by_ext[i].end());
    Z basic=0,connected=0,strong=0,lab_pairs=0,fslices=0,rects=0,hits=0;
    unordered_map<Set,Net> nets;
    unordered_map<Height,vector<Section>,Hash> cuts;
    Slices first(false),second(true);
    for(int j=0;j<int(rings.rows.size());j++){
        const auto& y=rings.rows[j];
        for(int i:partners[y.ext]){
            const auto& x=trees.rows[i];
            if(__builtin_popcount(x.zeros&y.zeros)<2)continue;
            basic++;
            Set mask=x.edges|y.edges;
            auto [it,fresh]=nets.try_emplace(mask);
            if(fresh)it->second=network(mask);
            auto& net=it->second;
            if(!net.dim)continue;
            connected++;
            if(!lab_rank(net,x.id,y.id))continue;
            strong++;
            lab_pairs+=Z(x.records.size())*y.records.size();
            Height h=join(x.h,y.h);
            auto [f,create]=cuts.try_emplace(h);
            if(create)f->second=fractions(h);
            for(auto& sec:f->second){
                fslices++;
                Set l=0,k=0;
                for(Set u=sec.f.used;u;u&=u-1){
                    int t=__builtin_ctz(u);
                    if(x.h[t]==h[t])l|=1u<<t;
                    if(y.h[t]==h[t])k|=1u<<t;
                }
                auto& u=first.get(i,x,l,q);
                if(u.empty())continue;
                auto& v=second.get(j,y,k,q);
                for(auto& left:u)for(auto& right:v)if(rank_f(sec,left.id,right.id)){
                    rects++;hits+=Z(left.members.size())*right.members.size();
                    out.emit(x,y,left,right,sec.f.p);
                }
            }
        }
    }
    out.dest<<"S "<<orders<<" "<<arms<<" "<<trees.rows.size()<<" "<<rings.rows.size()
        <<" "<<basic<<" "<<connected<<" "<<strong<<" "<<lab_pairs<<" "<<cuts.size()
        <<" "<<fslices<<" "<<rects<<" "<<hits<<"\n";
    out.dest.close();assert(out.dest.good());
    cerr<<"profile "<<p<<" lab "<<strong<<" heights "<<cuts.size()<<" boxes "<<rects
        <<" hits "<<hits<<" seconds "<<double(clock()-now)/CLOCKS_PER_SEC<<endl;
}
} // namespace ring7
int main(int argc,char** argv){
    ios::sync_with_stdio(false);
    cin.tie(nullptr);
    assert(argc>=3);
    ring7::read();
    for(int i=2;i<argc;i++){
        int p=atoi(argv[i]);
        ring7::solve_profile(p,string(argv[1])+to_string(p)+".txt");
    }
}
