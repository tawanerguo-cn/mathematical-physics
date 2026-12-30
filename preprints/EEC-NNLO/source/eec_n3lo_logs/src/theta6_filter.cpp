// Stage two: restore the attainable edge set, both bridge families and the
// original f rank. Coalesce only simultaneous permutations of a labelled cut.
#include "theta6_orbits.hpp"
using namespace th6;
using Item=pair<int,VecD>;
void run_filter(const Catalog& data,const string& source,const string& dest,int task,
                int parts,BridgeCatalog& catalog){
    auto t0=clock();
    Family f(task/parts);
    ifstream in(source+to_string(task)+".txt");
    assert(in.good());
    map<Linear,vector<Item>> work;
    string tok;
    while(in>>tok&&tok!="S"){
        int index=stoi(tok);
        auto& z=data.at(index);
        int q=3;
        for(auto& path:z)q+=int(path.size());
        Linear e{};
        for(int j=0;j<f.dim;j++)in>>e[j];
        VecD d{};
        for(int j=0;j<q;j++)in>>d[j];
        assert(in.good());
        work[e].emplace_back(index,d);
    }
    LL tail[8];
    for(auto& v:tail)in>>v;
    assert(tok=="S"&&tail[0]==task/parts&&in.good());
    JoinStats stats;
    LL count=0;
    vector<Code> rows;
    for(auto& [q,items]:work){
        Compare cmp(f,q,catalog,stats);
        for(auto& [j,d]:items){
            Block b(data[j]);Tables ts(b);
            Orbit orbit;
            cmp.visit(b,ts,d,[&](const th6::Group& x,const th6::Group& y,const Slice& cut,const Theta&){
                if(orbit.ties.empty())orbit.prepare(cmp.u,b,d,data);
                auto& left=catalog.trees(all);
                auto& right=catalog.sides(catalog.labels(b));
                for(auto& l:x.members)if(l.present(cut.used))
                    for(auto& h:y.members)if(h.present(cut.used)){
                        count++;
                        rows.push_back(orbit.finish(cmp.u,left.at(l.id),right.at(h.id)));
                    }
            });
        }
    }
    assert(stats.raw==tail[7]);
    sort(rows.begin(),rows.end());
    rows.erase(unique(rows.begin(),rows.end()),rows.end());
    ofstream out(dest+to_string(task)+".txt");
    for(auto& row:rows){
        out<<"F";
        for(auto q:row)out<<" "<<q;
        out<<"\n";
    }
    out<<"S "<<task<<" "<<work.size()<<" "<<stats.raw<<" "<<stats.maximal<<" "<<stats.joins
       <<" "<<stats.feasible<<" "<<stats.ranked<<" "<<stats.nonempty<<" "<<stats.hits
       <<" "<<count<<" "<<rows.size()<<"\n";
    out.close();assert(out.good());
    cerr<<"project "<<task<<" seconds "<<double(clock()-t0)/CLOCKS_PER_SEC
        <<" source "<<stats.raw<<" joins "<<stats.joins<<" hits "<<count<<" local "<<rows.size()<<endl;
}
int main(int argc,char** argv){
    ios::sync_with_stdio(false);cin.tie(nullptr);
    assert(argc>=5);
    prepare_solver();
    auto data=blocks();
    BridgeCatalog catalog;
    int parts=atoi(argv[1]);
    assert(parts>0);
    for(int i=4;i<argc;i++)run_filter(data,argv[2],argv[3],atoi(argv[i]),parts,catalog);
}
