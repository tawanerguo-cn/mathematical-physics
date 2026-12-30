// Five real particles and one irreducible two-loop block.
// Intersect with an exterior upper envelope before computing the unlifted rank.
#define FIBRE_LIBRARY
#include "fibre.cpp"
#include <cstring>
#include <ctime>
#include "cones.hpp"
struct Envelope{
    int d=0,j,g1,g2;
    Rvec x[5][5]{},t{},order{};
    Rvec A=axis(0),B=axis(1),W=axis(2);
    // kinds 0,1,2 describe the three choices of the highest spectator pair
    // if j joins the thermal component at height >=0. Kinds 3 and 4 have
    // a strictly lower spectator j, with its gap <=w or >=w respectively.
    void set(int p,int q,Rvec val){x[p][q]=x[q][p]=val;}
    Envelope(int special,int kind):j(special){
        g1=j==2?3:2;
        g2=j==4?3:4;
        set(0,1,A+B+W);
        set(0,g1,A);set(0,g2,A);
        set(1,g1,B);set(1,g2,B);
        if(kind<3){
            d=6;
            t=axis(3);
            Rvec l=axis(4),extra=axis(5);
            set(0,j,A+t);set(1,j,B+t);
            set(g1,g2,kind==0?l+extra:l);
            set(g1,j,kind==1?t+l+extra:t+l);
            set(g2,j,kind==2?t+l+extra:t+l);
            order=t+l+l+extra;
        }else{
            auto G=axis(3),H=axis(4);
            set(g1,g2,G);set(g1,j,H);set(g2,j,H);
            order=G+H;
            if(kind==3){
                d=6;
                t=H+axis(5);
                W=W+axis(5);
                set(0,1,A+B+W);
                set(0,j,A+t);set(1,j,B+t);
            }else{
                d=7;
                t=H+W+axis(5)+axis(6);
                set(0,j,A+H+W+axis(6));
                set(1,j,B+H+W+axis(5));
            }
        }
    }
    vector<Rvec> caps(int mask){
        std::set<Rvec> vals;
        for(auto [u,v]:slots[mask])vals.insert(x[u][v]);
        vector<Rvec> ans;
        for(const auto& f:vals){
            bool dominated=false;
            for(const auto& q:vals)if(q!=f){
                bool weak=true;
                for(int j=0;j<d;j++)if(f[j]<q[j])weak=false;
                if(weak){dominated=true;break;}
            }
            if(!dominated)ans.push_back(f);
        }
        return ans;
    }
};
struct Tree2{
    int size;
    vector<pair<int,int>> twins;
    vector<array<int,4>> triples;
    vector<Vec> bridges;
};

using Cones=vector<cones::Ray>;
struct Test {
    Envelope P;
    const Tree2& graph;
    int kind,lo,dim;
    vector<tuple<int,int,int>> bridges;
    vector<vector<Rvec>> bounds;
    vector<int> slack;
    set<Rvec> walls;
    int U;
    Test(int p,int c,const Tree2& g):P(p,c),graph(g),kind(c){
        lo=P.d;
        U=lo+g.size;
        dim=U+1;
        for(auto [i,j]:g.twins)
            walls.insert(axis(U)-axis(lo+i)-axis(lo+j));
        for(auto [i,j,k,mask]:g.triples){
            for(const auto& cap:P.caps(mask))
                walls.insert(axis(U)+cap-axis(lo+i)-axis(lo+j)-axis(lo+k));
        }
        set<int> masks;
        for(const auto& v:g.bridges)masks.insert(v.begin(),v.end());
        map<vector<Rvec>,int> lut;
        for(int q:masks){
            auto cap=P.caps(q);
            if(cap.size()==1||lut.count(cap))continue;
            int v=lut[cap]=dim++;
            assert(v<K);
            for(int j=1;j<(int)cap.size();j++)walls.insert(cap[j]-cap[0]+axis(v));
            bounds.push_back(cap);
            slack.push_back(v);
        }
    }
    bool good(const Rvec& v)const {
        if(!dot(P.W,v)||(!v[0]&&!v[1]))return false;
        int mx=-1;
        for(auto [i,j]:graph.twins)mx=max(mx,v[lo+i]+v[lo+j]);
        if(mx!=v[U])return false;
        for(int i=0;i<(int)bounds.size();i++){
            int m=INT_MAX;
            for(const auto& row:bounds[i])m=min(m,dot(row,v));
            if(dot(bounds[i][0],v)-v[slack[i]]!=m)return false;
        }
        return true;
    }
    vector<Rvec> rays()const{
        auto seen=cones::dd(dim,vector<Rvec>(walls.begin(),walls.end()));
        vector<Rvec> result;
        for(const auto& ray:seen)if(good(ray.a))result.push_back(ray.a);
        return result;
    }
};
struct CTag {
    array<int,5> ex{}; // a,b,w,q_D,t
    array<int,10> order{}; // d of the block, q_U last
    array<int,32> ba{}; // order of any bridge
};
Z eligible=0,trials=0,solved=0,ntests=0;
bool rank2(const Fibre& f,const Vec& masks,const Tree2& block,const CTag& values){
    int lo=r+masks.size();
    int d=lo+block.size;
    assert(d<=K);
    Exact A;
    Rvec rep[K]{};
    bool seen[K]{};
    auto feed=[&](int mask,int val,const Rvec& v){
        for(auto [i,j]:slots[mask]){
            int k=var(i,j);
            if(hh[i][j]!=val||!((f.used>>(k-r))&1))continue;
            if(!seen[k]){seen[k]=true;rep[k]=v;}
            else A.add(v-rep[k],d);
        }
    };
    int pos=r;
    for(int m0:masks)feed(m0,values.ba[m0],axis(pos++));
    auto& u=values.order;
    Rvec first{};bool ok=false;
    for(auto [i,j]:block.twins)if(u[i]+u[j]==u[9]){
        Rvec val=axis(lo+i)+axis(lo+j);
        if(!ok){ok=true;first=val;}
        else A.add(val-first,d);
    }
    assert(ok);
    for(auto [i,j,k,mask]:block.triples)
        feed(mask,u[i]+u[j]+u[k]-u[9],axis(lo+i)+axis(lo+j)+axis(lo+k)-first);
    if(A.rank+(int)f.eq.size()<d-1)return false;
    for(auto& v:f.eq){
        Rvec row{};
        for(int i=0;i<r;i++)row[i]=v[i];
        for(int i=r;i<r+n*(n-1)/2;i++)if(v[i]){
            assert(seen[i]);
            for(int j=r;j<d;j++)row[j]+=v[i]*rep[i][j];
        }
        A.add(row,d);
    }
    assert(A.rank<d);
    return A.rank==d-1;
}
set<Vec> records;
void verify(int id,int j,const Tree2& g,const CTag& q){
    int local[5][5];
    for(int i=0;i<n;i++)for(int u=0;u<n;u++)local[i][u]=NEG;
    auto& d=q.order;
    for(auto [v,y,t,mask]:g.triples){
        int h=d[v]+d[y]+d[t]-d[9];
        for(auto [l,k]:slots[mask])local[l][k]=local[k][l]=max(h,local[l][k]);
    }
    a=q.ex[0];b=q.ex[1];w=q.ex[2];
    S=q.ex[3]+q.ex[4];
    Point p{};
    p[j-2]=q.ex[4];p[5]=1;
    map<Key,Fibre> bykey;
    for(int y=0;y<(int)g.bridges.size();y++){
        auto& masks=g.bridges[y];
        for(int i=0;i<n;i++)for(int k=0;k<n;k++)hh[i][k]=local[i][k];
        for(int m0:masks)for(auto [i,k]:slots[m0])
            hh[i][k]=hh[k][i]=max(hh[i][k],q.ba[m0]);
        Key key{};
        for(int i=1;i<n;i++)for(int k=0;k<i;k++){
            assert(hh[i][k]<100);
            key.at(hdr(i,k))=hh[i][k]==NEG?-100:hh[i][k];
        }
        ntests++;
        auto [it,added]=bykey.try_emplace(key);
        Fibre& f=it->second;
        if(added&&!relations(f,p))f.p[5]=0;
        if(!f.p[5])continue;
        solved++;
        if(!rank2(f,masks,g,q))continue;
        Vec rec={id,y,a,b,w,q.ex[3],p[0],p[1],p[2]};
        for(int i=0;i<g.size;i++)rec.push_back(d[i]);
        for(int m0:masks)rec.push_back(q.ba[m0]);
        int div=0;
        for(int i=2;i<(int)rec.size();i++)div=gcd(div,rec[i]);
        for(int i=2;i<(int)rec.size();i++)rec[i]/=div;
        records.insert(rec);
    }
}

int main(int argc,char**argv){
    ios::sync_with_stdio(false);cin.tie(nullptr);
    n=5;m=31;r=3;
    slots.resize(m+1);
    for(int q=1;q<=m;q++)
        for(int i=0;i<n;i++)if(q>>i&1)
            for(int j=0;j<i;j++)if(q>>j&1)slots[q].emplace_back(i,j);
    enum_forests(2,Forest{});
    int count;
    cin>>count;
    for(int id=0;id<count;id++){
        int A,B,C;
        Tree2 g;
        cin>>g.size>>A>>B>>C;
        g.twins.resize(A);
        g.triples.resize(B);
        g.bridges.resize(C);
        for(auto &[i,j]:g.twins)cin>>i>>j;
        for(auto &row:g.triples)for(auto& v:row)cin>>v;
        for(auto &row:g.bridges){
            int k;cin>>k;
            row.resize(k);for(auto& v:row)cin>>v;
        }
        if(argc>1&&id<atoi(argv[1]))continue;
        if(argc>2&&id>=atoi(argv[2]))break;
        assert(cin.good()&&g.size<=9);
        for(int j=2;j<5;j++)for(int kind=0;kind<5;kind++){
            Test t(j,kind,g);
            auto rays=t.rays();
            trials++;
            for(const auto& v:rays){
                CTag tag{};
                tag.ex={v[0],v[1],dot(t.P.W,v),dot(t.P.order,v),dot(t.P.t,v)};
                for(int i=0;i<g.size;i++)tag.order[i]=v[t.lo+i];
                tag.order[9]=v[t.U];
                tag.ba.fill(INT_MAX);
                for(int q=1;q<32;q++)for(auto [l,h]:slots[q])
                    tag.ba[q]=min(tag.ba[q],dot(v,t.P.x[l][h]));
                verify(id,j,g,tag);
                eligible++;
            }
        }
        if(id%10==0)cerr<<"block "<<id<<" cones "<<trials<<" largest "<<cones::highwater<<" rays "
            <<cones::totalrays<<" kept "<<eligible<<" tests "<<ntests<<" active "<<solved<<" hits "<<records.size()
            <<" time "<<(double(clock())/CLOCKS_PER_SEC)<<endl;
    }
    for(auto& rec:records){
        cout<<"X";
        for(int v:rec)cout<<" "<<v;
        cout<<"\n";
    }
    cout<<"S "<<trials<<" "<<cones::highwater<<" "<<cones::totalrays<<" "<<eligible<<" "<<ntests<<" "<<solved<<" "<<records.size()<<"\n";
    cerr<<"theta passed, records "<<records.size()<<endl;
}
