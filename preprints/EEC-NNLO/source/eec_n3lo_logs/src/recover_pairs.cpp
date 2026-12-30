// Enumerate or count the binary refinements of one reduced pair record.
// Input uses the same bit ordering as grounded.cpp. Each detail line (mode
// expand) carries its line index among X records, starting at 0.
#define TREE_GROUND_LIB
#include "grounded.cpp"

struct Counts{
    using Cell=map<int,Z>;
    Cell dp[M];
    int need[M],all;
    bool allowed[M];
    Counts(const Lab& lab,const Masks& masks,int used,bool enforce){
        assert(masks.back()==m);
        all=(1<<(masks.size()-1))-1;
        for(int x=1;x<=m;x++){
            need[x]=0;
            if(!(x&(x-1))){
                allowed[x]=true;dp[x][0]=1;
                continue;
            }
            bool in=false;
            for(int j=0;j<(int)masks.size();j++){
                int y=masks[j];
                if((x&y)==x&&lab.h[x]==lab.h[y])in=true;
                if(x==y&&x!=m)need[x]=1<<j;
            }
            if(!in){allowed[x]=false;continue;}
            bool ok=!enforce;
            if(!ok)for(int i=0;i<n;i++)if(x>>i&1)
                for(int j=0;j<i;j++)if((x>>j&1)&&(used>>offset(i,j)&1)&&hh[i][j]==lab.h[x])ok=true;
            if(!(allowed[x]=ok))continue;
            int low=x&(-x);
            for(int l=(x-1)&x;l;l=(l-1)&x)if(l&low){
                int rr=x^l;
                for(const auto& a:dp[l])for(const auto& b:dp[rr])
                    dp[x][a.first|b.first|need[x]]+=a.second*b.second;
            }
        }
    }
    Z count()const{
        Z total=0;
        for(auto [u,k]:dp[m])for(auto [v,h]:dp[m])if(u<=v&&(u|v)==all)
            total+=(u==v?k*(k+1)/2:k*h);
        return total;
    }
    map<pair<int,int>,vector<Masks>> cache;
    const vector<Masks>& expand(int x,int goal){
        auto [it,ok]=cache.try_emplace({x,goal});
        auto& out=it->second;
        if(!ok)return out;
        if(!(x&(x-1)))out.push_back({});
        else{
            int low=x&(-x);
            for(int l=(x-1)&x;l;l=(l-1)&x)if(l&low){
                int rr=x^l;
                for(auto [u,a]:dp[l])for(auto [v,b]:dp[rr])if((u|v|need[x])==goal)
                    for(const auto& f:expand(l,u))for(const auto& g:expand(rr,v)){
                        Masks t;
                        merge(f.begin(),f.end(),g.begin(),g.end(),back_inserter(t));
                        if(x!=m)t.push_back(x);
                        out.push_back(move(t));
                    }
            }
        }
        assert((Z)out.size()==dp[x].at(goal));
        return out;
    }
    void emit(int index){
        Z total=0;
        for(auto [u,k]:dp[m])for(auto [v,h]:dp[m])if(u<=v&&(u|v)==all){
            for(const auto& f:expand(m,u))for(const auto& g:expand(m,v)){
                if(u==v&&f>g)continue;
                total++;
                cout<<"P "<<index;
                for(int q:min(f,g))cout<<' '<<q;
                for(int q:max(f,g))cout<<' '<<q;
                cout<<'\n';
            }
        }
        assert(total==count());
    }
};
int main(int argc,char **argv){
    ios::sync_with_stdio(false);cin.tie(nullptr);
    init();
    assert(argc==2||argc==3);
    ifstream f(argv[1]);assert(f.good());
    string line;int index=0;Z hits=0;
    bool details=argc==3&&string(argv[2])=="expand";
    while(getline(f,line))if(!line.empty()&&line[0]=='X'){
        istringstream in(line);
        int id,used,q;Z count;char kind;
        in>>kind>>id>>count>>used;
        Point p{};
        for(int j=0;j<r;j++)in>>p[j];
        in>>p[R];assert(p[R]>0);
        Masks masks;
        while(in>>q)masks.push_back(q);
        assert(in.eof()&&masks.size()<=2*R+1);
        const auto& lab=prof.at(id);
        assert(screen(lab,masks));
        Range at_point(p);
        assert(at_point.active()&&at_point.used==used&&at_point.rank(lab,masks));
        Counts loose(lab,masks,used,false),strict(lab,masks,used,true);
        assert(loose.count()==count);
        Z exact=strict.count();assert(0<=exact&&exact<=count);
        hits+=exact;
        cout<<"R "<<index<<' '<<count<<' '<<exact<<'\n';
        if(details)strict.emit(index);
        index++;
    }
    cout<<"S "<<n<<' '<<index<<' '<<hits<<endl;
}
