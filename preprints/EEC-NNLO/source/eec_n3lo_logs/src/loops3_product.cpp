// Additional check for an independent one-loop ring in the last exterior case.
#define main loops3_entry
#include "loops3_cones.cpp"
#undef main
int main(){
    ios::sync_with_stdio(false);cin.tie(nullptr);
    int nc;cin>>nc;assert(nc>0);
    vector<Chart> cells(nc);vector<vector<V>> transforms(nc);
    for(int i=0;i<nc;i++){
        auto& x=cells[i];x.read();assert(!x.free&&x.n<=8);
        transforms[i].resize(x.n);
        for(auto& v:transforms[i])for(int j=0;j<7;j++)cin>>v[j];
    }
    int m,l,nt,nf,nconfig,id=0;
    while(cin>>m>>l>>nt>>nf>>nconfig){
        Block g{m,l};g.trees.resize(nt);g.forests.resize(nf);
        for(int& v:g.trees)cin>>v;
        for(auto& w:g.forests)cin>>w.code>>w.mask;
        g.build();
        auto original=g.forests;
        ll stats[8]{};
        for(int k=0;k<nconfig;k++){
            int loc[5];
            for(int& s:loc)cin>>s;
            assert(cin.good());
            int lut[32]{};
            for(int x=1;x<32;x++)for(int j=0;j<5;j++)
                if(loc[j] && ((x>>(loc[j]-1))&1))lut[x]|=1<<j;
            g.forests.clear();
            for(auto v:original)if(pc(lut[v.mask])>1)g.forests.push_back({v.code,lut[v.mask]});
            assert(!g.forests.empty());
            set<V> seen;
            for(int i=0;i<nc;i++){
                auto& c=cells[i];
                Scan run(c,g);auto rays=run.solve();
                stats[0]++;
                stats[1]+=rays.size();stats[2]=max(stats[2],ll(run.peak));stats[3]+=run.trials;stats[4]+=run.tests;
                for(auto& z:rays){
                    V vv{};
                    for(int j=0;j<c.n;j++)for(int t=0;t<7;t++)vv[t]+=z.v[j]*transforms[i][j][t];
                    if(!(vv[0]||vv[1]) || !vv[2])continue;
                    stats[5]++;
                    if(z.h[31] || *min_element(z.v.begin()+c.n,z.v.begin()+c.n+m)<0)continue;
                    stats[6]++;
                    if(!fixed_block(c,g,z))continue;
                    for(int j=0;j<=m;j++)vv[j+7]=z.v[c.n+j];
                    int div=0;for(int t:vv)div=gcd(div,t);
                    for(int& t:vv)t/=div;
                    seen.insert(vv);
                }
            }
            for(auto& z:seen){
                stats[7]++;
                cout<<"R "<<id<<" "<<k<<" 4";
                for(int j=0;j<=m+7;j++)cout<<" "<<z[j];
                cout<<"\n";
            }
        }
        cout<<"S "<<id;for(ll v:stats)cout<<" "<<v;cout<<endl;
        cerr<<"block "<<id<<" m="<<m<<" cases="<<stats[0]<<" peak="<<stats[2]
            <<" kept="<<stats[7]<<" time="<<double(clock())/CLOCKS_PER_SEC<<endl;
        id++;
    }
}
