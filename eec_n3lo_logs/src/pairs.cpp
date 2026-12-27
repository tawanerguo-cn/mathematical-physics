#include "tree_exchange.hpp"
int main(){
    ios::sync_with_stdio(false);
    cin.tie(nullptr);
    int np;
    cin>>n>>np;
    assert(n>=4&&n<=7);
    m=(1<<n)-1;
    const auto& data=trees(m);
    Z total=0,con=0,finished=0;
    for(int id=0;id<np;id++){
        for(int i=0;i<n;i++)cin>>e[i];
        for(int i=0;i<n;i++)for(int j=0;j<n;j++)cin>>z[i][j];
        prepare();
        vector<Part> classes;
        partition(classes,data);
        Z tested=0,connected_count=0,success=0;
        vector<Edge> edges;
        vector<int> masks(2*n);
        for(int i=0;i<(int)classes.size();i++){
            const auto& a=classes[i];
            for(int j=0;j<=i;j++){
                const auto& b=classes[j];
                if(a.B.r+b.B.r-shared.r<nv-1)break;
                Basis C=a.B;
                C.absorb(b.B,nv);
                if(C.r<nv-1)continue;
                for(auto u:a.ids)for(auto v:b.ids){
                    if(i==j&&v>u)continue;
                    tested++;
                    masks.resize(2*n);
                    auto jj=set_union(data[u].begin(),data[u].end(),data[v].begin(),data[v].end(),masks.begin());
                    masks.resize(jj-masks.begin());
                    if(!connected(masks,edges))continue;
                    connected_count++;
                    if(!extreme(masks,edges))continue;
                    success++;
                    cout<<"X "<<id;
                    for(int q:data[u])cout<<' '<<q;
                    for(int q:data[v])cout<<' '<<q;
                    cout<<'\n';
                }
            }
        }
        total+=tested;
        con+=connected_count;
        finished+=success;
        cout<<"S "<<id<<" "<<classes.size()<<" "<<tested<<" "<<connected_count<<" "<<success<<'\n';
        if(id%10==0)cerr<<"paired "<<id<<"/"<<np<<" "<<classes.size()<<" "<<total<<" "<<con<<" "<<finished<<endl;
    }
    cerr<<"complete n="<<n<<" trees="<<data.size()<<" profiles="<<np<<" filtered="<<total<<" connected="<<con<<" kept="<<finished<<endl;
}
