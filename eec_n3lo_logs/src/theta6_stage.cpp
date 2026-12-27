// Stage one: all exterior f cones and internally pinned theta lengths.
#include "theta6_cones.hpp"
#include "theta6_symmetry.hpp"
#include "theta6_linear.hpp"
#include <fstream>
using namespace th6;
struct Batch {
    int id;
    Family family;
    Chart chart;
    Stats total;
    LL selected=0,pinned=0,cases=0;
    explicit Batch(int p):id(p),family(p),chart(family){}
    void solve(const Block& b,int index,ostream& dest){
        Tables tables(b);
        int possible=1;
        for(auto& t:b.terms)if(t.group<3)possible|=1<<t.group;
        for(int l=0;l<3;l++)if(possible>>l&1){
            cases++;
            Solver run(family,chart,b,l,total);
            auto seen=run.run();
            for(auto& v:seen){
                int s=v[run.scale],d=v[run.delta];
                if(!d&&l)continue;
                selected++;
                VecD order{};
                for(int i=0;i<b.size;i++){
                    order[i]=s-(b.path_of[i]==l?0:d)-v[run.gap+i];
                    assert(order[i]>=0);
                }
                array<int,64> caps{};
                for(int m=3;m<64;m++)if(ones(m)>=2)caps[m]=minimum(family.upper[m],v);
                if(!tables.internal(order,2*s-d,caps))continue;
                pinned++;
                dest<<index;
                for(int i=0;i<family.dim;i++)dest<<" "<<v[i];
                for(int i=0;i<b.size;i++)dest<<" "<<order[i];
                dest<<"\n";
            }
        }
    }
    void summary(ostream& out,int input){
        out<<"S "<<id<<" "<<input<<" "<<cases<<" "<<total.cuts<<" "<<total.high<<" "
           <<total.outputs<<" "<<selected<<" "<<pinned<<endl;
    }
};
int main(int argc,char** argv){
    ios::sync_with_stdio(false);cin.tie(nullptr);
    assert(argc>=2);
    auto data=blocks();
    auto classes=chart_orbits();
    auto lower=smaller(data);
    int shards=atoi(argv[1]);assert(shards>0);
    if(argc==2){
        int sum=0;
        for(auto [k,mask]:classes){
            int count=0;
            for(auto i:lower)count+=!(i&mask);
            cout<<"C "<<k<<" "<<mask<<" "<<count<<endl;
            sum+=count;
        }
        cout<<"A "<<data.size()<<" "<<classes.size()<<" "<<sum<<endl;
        return 0;
    }
    assert(argc>=4);
    for(int i=3;i<argc;i++){
        int job=atoi(argv[i]),kind=job/shards,part=job%shards;
        assert(classes.count(kind));
        int group=classes.at(kind);
        LL t0=clock();
        Batch query(kind);
        int count=0;
        string path=string(argv[2])+to_string(job)+".txt";
        ofstream f(path);assert(f.good());
        for(int p=0;p<int(data.size());p++)if(!(lower[p]&group)){
            if(count++%shards!=part)continue;
            Block b(data[p]);
            query.solve(b,p,f);
        }
        int total=(count+shards-1-part)/shards;
        query.summary(f,total);
        f.close();assert(f.good());
        cerr<<"job "<<job<<" seconds "<<double(clock()-t0)/CLOCKS_PER_SEC<<" ";
        query.summary(cerr,total);
    }
}
