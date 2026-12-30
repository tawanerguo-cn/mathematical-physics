// Merge all symmetry classes, check the unreduced f rank and both lab origins.
#include "theta6_lab.hpp"
using namespace th6;
using Both=array<vector<Pt>,2>;
// Number of label assignments modulo the automorphisms of the decorated graph.
// Keep the theta side distinguished. Simultaneous swaps of the current sides do
// not count as another labelled sample.
struct Multiplicity {
    Code previous{};
    vector<Perm> stable;
    int operator()(const Candidate& c){
        const auto& code=c.code;
        if(!equal(code.begin(),code.begin()+19,previous.begin())){
            previous=code;
            stable.clear();
            Arms d;
            int col=9;
            for(int i=0;i<3;i++)for(size_t j=0;j<=c.block.arms[i].size();j++)d[i].push_back(code[col++]);
            auto match=[&](Arms arms,Arms vals){
                if(std::tie(arms[2],vals[2])<std::tie(arms[1],vals[1])){
                    arms[2].swap(arms[1]);vals[2].swap(vals[1]);
                }
                return arms==c.block.arms&&vals==d;
            };
            Perm p=th6::perm(0);
            do{
                bool keep=true;
                for(int j=2;j<6;j++)if(code[j+2]!=code[p[j]+2])keep=false;
                if(!keep)continue;
                for(int q=0;q<=int(code[0]==code[1]);q++){
                    p[0]=q;p[1]=1-q;
                    Arms x=c.block.arms,y=d;
                    for(auto& a:x)for(int& s:a)s=rename_mask(s,p);
                    bool ok=match(x,y);
                    for(auto& a:x)reverse(a.begin(),a.end());
                    for(auto& a:y)reverse(a.begin(),a.end());
                    if(ok||match(x,y))stable.push_back(p);
                }
            }while(next_permutation(p.begin()+2,p.end()));
        }
        int count=0;
        for(auto& p:stable){
            bool ok=true;
            for(int j=19;j<27;j++)if(code[j]){
                int lo=j>=23?23:19;
                int value=encode(rename_mask(code[j]>>8,p),code[j]&255);
                if(find(code.begin()+lo,code.begin()+lo+4,value)==code.begin()+lo+4){ok=false;break;}
            }
            count+=ok;
        }
        assert(count>0&&48%count==0);
        return 48/count;
    }
};
Code example59(const Catalog& data){
    Family f(27);
    Linear ext={1,0,0,1,0,1,0,0};
    Exterior x(f,ext);
    Block b(Arms{Mat{8,0},Mat{21},Mat{34}});
    VecD d={2,1,0,2,1,2,1};
    Orbit orbit;
    orbit.prepare(x,b,d,data);
    assert(x.bound[51]==1&&x.bound[3]==2&&x.bound[48]==2&&x.bound[12]==0);
    assert(x.bound[21]==1&&x.bound[17]==3&&x.bound[34]==1);
    return orbit.finish(x,Mat{51,3,48,12},Mat{21,17,34});
}
int main(int argc,char** argv){
    ios::sync_with_stdio(false);cin.tie(nullptr);
    assert(argc>=3);
    prepare_solver();
    auto data=blocks();
    auto trees=spanning();
    auto expected=example59(data);
    set<Code> labels;
    for(int a=3;a<argc;a++){
        ifstream in(string(argv[1])+argv[a]+".txt");
        assert(in.good());
        string key;
        int count=0;
        while(in>>key&&key=="F"){
            Code code;
            for(auto& e:code)in>>e;
            assert(in.good());
            labels.insert(code);count++;
        }
        LL stats[11];
        for(auto& t:stats)in>>t;
        assert(in.good()&&key=="S"&&stats[0]==atoi(argv[a])&&stats[10]==count);
    }
    if(argc==3)labels.insert(expected); // single example test
    cerr<<"unique "<<labels.size()<<endl;
    ofstream out(argv[2]);
    assert(out.good());
    map<Frame,Both> cache;
    Multiplicity labels_per_orbit;
    map<Pt,int> ids;
    set<int> touched;
    int witness=-1,total=0,n0=0,n1=0,nboth=0;
    LL verified=0;
    for(auto& code:labels){
        Candidate pick(code,data);
        FaceData face(pick);
        assert(face.verify_f(pick));
        auto [it,built]=cache.try_emplace(face.frame);
        if(built)for(int j=0;j<2;j++)it->second[j]=face.frame.search(j,trees);
        vector<int> found[2];
        for(int j=0;j<2;j++)for(auto& p:it->second[j]){
            verified++;
            if(face.verify_lab(j,p)){
                auto [id,made]=ids.try_emplace(p,int(ids.size()));
                found[j].push_back(id->second);
            }
        }
        n0+=!found[0].empty();n1+=!found[1].empty();
        bool ok=!found[0].empty()&&!found[1].empty();
        nboth+=ok;
        touched.insert(code[8]);
        if(code==expected){
            witness=total;
            assert(ok&&pick.U()==4&&pick.S()==4);
        }
        out<<"R";
        for(int j:code)out<<" "<<j;
        out<<" "<<face.U<<" "<<labels_per_orbit(pick);
        for(auto& arm:found){
            out<<" "<<arm.size();
            for(int v:arm)out<<" "<<v;
        }
        out<<"\n";
        if((++total%50000)==0)cerr<<"done "<<total<<" hits "<<nboth<<" frames "<<cache.size()<<endl;
    }
    for(auto& [pt,id]:ids){
        out<<"E "<<id;
        for(int x:pt)out<<" "<<x;
        out<<"\n";
    }
    for(int k:touched){
        out<<"B "<<k;
        for(auto& side:data.at(k)){
            out<<" "<<side.size();
            for(int x:side)out<<" "<<x;
        }
        out<<"\n";
    }
    out<<"S "<<total<<" "<<cache.size()<<" "<<verified<<" "<<n0<<" "<<n1<<" "<<nboth<<" "<<witness<<"\n";
    out.close();assert(out.good());
    cerr<<"common "<<nboth<<" of "<<total<<" frames "<<cache.size()<<" trees "<<verified
        <<" example59 "<<witness<<" sec "<<double(clock())/CLOCKS_PER_SEC<<endl;
}
