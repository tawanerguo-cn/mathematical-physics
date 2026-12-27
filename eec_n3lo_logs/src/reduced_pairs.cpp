#include "tree_exchange.hpp"

using Map=map<Tree,Z>;
Map sub[M];
const Map& reduced(int x){
    auto &dp=sub[x];
    if(!dp.empty())return dp;
    if(!(x&(x-1)))dp[{}]=1;
    else{
        int low=x&(-x);
        for(int l=(x-1)&x;l;l=(l-1)&x)if(l&low){
            int r=x^l;
            for(auto &[a,na]:reduced(l))for(auto &[b,nb]:reduced(r)){
                Tree v;
                auto end1=a.end(),end2=b.end();
                if(!a.empty()&&value[l]==value[x])--end1;
                if(!b.empty()&&value[r]==value[x])--end2;
                merge(a.begin(),end1,b.begin(),end2,back_inserter(v));
                v.push_back(x);
                dp[v]+=na*nb;
            }
        }
    }
    return dp;
}
void compress(Tree& masks){
    int j=0;
    for(int q:masks){
        bool ok=true;
        for(int y:masks)if(q<y&&(q&y)==q&&value[q]==value[y]){ok=false;break;}
        if(ok)masks[j++]=q;
    }
    masks.resize(j);
}
int main(int argc,char **argv){
    ios::sync_with_stdio(false);
    cin.tie(nullptr);
    int np;
    cin>>n>>np;
    assert(n>=4&&n<=8);
    m=(1<<n)-1;
    Z total=0,con=0,finished=0;
    int step=argc>1?atoi(argv[1]):1;
    int start=argc>2?atoi(argv[2]):0;
    for(int id=0;id<np;id++){
        for(int i=0;i<n;i++)cin>>e[i];
        for(int i=0;i<n;i++)for(int j=0;j<n;j++)cin>>z[i][j];
        if(id%step!=start)continue;
        prepare(true);
        if(value[m]>0){cout<<"M "<<id<<'\n';continue;}
        for(auto& t:sub)t.clear();
        vector<Tree> data;
        vector<Z> ways;
        Z full=0;
        for(const auto &p:reduced(m)){
            data.push_back(p.first);ways.push_back(p.second);full+=p.second;
        }
        assert((full==array<int,9>{0,1,1,3,15,105,945,10395,135135}[n]));
        for(const Row& x:need[m])shared.add(x,nv);
        vector<Part> classes;
        partition(classes,data);
        Z tested=0,connected_count=0,success=0;
        Z actual=0;
        vector<Edge> edges;
        vector<int> masks(2*n);
        map<Tree,Z> ans;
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
                    compress(masks);
                    auto mult=u==v?ways[u]*(ways[u]+1)/2:ways[u]*ways[v];
                    actual+=mult;
                    ans[masks]+=mult;
                }
            }
        }
        total+=tested;
        con+=connected_count;
        finished+=success;
        for(auto &[v,count]:ans){
            cout<<"X "<<id<<' '<<count;
            for(int q:v)cout<<' '<<q;
            cout<<'\n';
        }
        cout<<"S "<<id<<" "<<data.size()<<' '<<classes.size()<<" "<<tested<<" "<<connected_count<<" "<<success<<" "<<ans.size()<<" "<<actual<<endl;
        if(id%10==0||ans.size())cerr<<"paired "<<id<<"/"<<np<<" "<<data.size()<<" "<<classes.size()<<" "<<total<<" "<<con<<" "<<finished<<" "<<ans.size()<<endl;
    }
    cerr<<"complete n="<<n<<" profiles="<<np<<" filtered="<<total<<" connected="<<con<<" kept="<<finished<<endl;
}
