#pragma once
#include "theta6_orbits.hpp"
// Direct inverse test of the two angle fans, retaining all physical lengths.
// No lab hierarchy or energy pattern is prescribed.
namespace th6 {
using Pt=array<int,5>;
using VecE=array<int,6>;
using Weights=array<int,15>;
struct Tree6 {
    int edges;
    Pt row;
};
inline vector<Tree6> spanning(){
    vector<Tree6> out;
    set<int> keys;
    for(int z=0;z<1296;z++){
        int code=z,word[4],d[6]={1,1,1,1,1,1};
        for(int& a:word){a=code%6;code/=6;d[a]++;}
        Tree6 t{};
        for(int i=2;i<6;i++)t.row[i-2]=2-d[i];
        for(int a:word){
            int j=0;
            while(d[j]!=1)j++;
            assert(j<6&&j!=a);
            t.edges|=1<<slot(a,j);
            d[a]--;d[j]--;
        }
        int l=0;while(!d[l])l++;
        int h=l+1;while(!d[h])h++;
        assert(h<6);
        t.edges|=1<<slot(l,h);
        assert(ones(t.edges)==5&&keys.insert(t.edges).second);
        out.push_back(t);
    }
    return out;
}
inline int evaluate(const Pt& row,const Pt& v){
    LL val=0;for(int j=0;j<5;j++)val+=LL(row[j])*v[j];
    assert(abs(val)<1000000000);
    return int(val);
}
struct Vertex {
    Pt pt{};
    __uint128_t eq=0;
};
inline vector<Pt> vertices(const vector<Pt>& walls,int sum){
    if(sum<0)return {};
    // Closed simplex, with sum upper bound supplied by the star at leg 1.
    vector<Vertex> v;
    for(int k=0;k<5;k++){
        Vertex a;
        a.pt[4]=1;
        if(k<4)a.pt[k]=sum;
        a.eq=31^(1<<k);
        if(!sum)a.eq=31;
        v.push_back(a);
        if(!sum)break;
    }
    int nfaces=5;
    for(auto& cut:walls){
        vector<int> low,high;
        int n=int(v.size());
        vector<int> score(n);
        for(int i=0;i<n;i++){
            score[i]=evaluate(cut,v[i].pt);
            if(score[i]<0)low.push_back(i);
            if(score[i]>0)high.push_back(i);
        }
        if(high.empty())continue;
        assert(nfaces<128);
        __uint128_t bit=__uint128_t(1)<<nfaces++;
        vector<Vertex> out;
        for(int k=0;k<n;k++)if(score[k]<=0){
            out.push_back(v[k]);
            if(!score[k])out.back().eq|=bit;
        }
        for(int i:low)for(int j:high){
            auto both=v[i].eq&v[j].eq;
            if(__builtin_popcountll(U64(both))+__builtin_popcountll(U64(both>>64))<3)continue;
            bool edge=true;
            for(int k=0;k<n;k++)if(k!=i&&k!=j&&(v[k].eq&both)==both){edge=false;break;}
            if(!edge)continue;
            Vertex a;
            a.eq=both|bit;
            LL raw[5],g=0;
            for(int k=0;k<5;k++){
                raw[k]=LL(score[j])*v[i].pt[k]-LL(score[i])*v[j].pt[k];
                g=gcd(g,raw[k]);
            }
            assert(g);
            for(int k=0;k<5;k++){
                assert(raw[k]>=0&&raw[k]/g<100000);
                a.pt[k]=int(raw[k]/g);
            }
            out.push_back(a);
        }
        v.swap(out);
        if(v.empty())break;
    }
    vector<Pt> out;
    for(auto& x:v)out.push_back(x.pt);
    sort(out.begin(),out.end());
    assert(adjacent_find(out.begin(),out.end())==out.end());
    return out;
}
struct Frame {
    Weights h{};
    int alpha,beta,w,S;
    bool operator<(const Frame& f) const {
        return std::tie(alpha,beta,w,S,h)<std::tie(f.alpha,f.beta,f.w,f.S,f.h);
    }
    vector<Pt> search(int origin,const vector<Tree6>& trees)const{
        assert(origin==0||origin==1);
        if(h[0]>alpha+beta+w)return {};
        Weights raw=h;
        for(int j=2;j<6;j++){
            raw[slot(0,j)]-=alpha;raw[slot(1,j)]-=beta;
            raw[slot(origin,j)]=max(0,raw[slot(origin,j)]);
        }
        raw[0]=w;
        map<Pt,int> tight;
        for(auto& t:trees){
            int value=-S-w;
            for(int k=t.edges;k;k&=k-1)value+=raw[low(k)];
            auto [it,added]=tight.try_emplace(t.row,value);
            if(!added&&it->second<value)it->second=value;
        }
        assert(tight.size()==70);
        vector<Pt> cuts;
        for(auto& [r,bound]:tight){
            auto row=r;row[4]=bound;
            cuts.push_back(row);
        }
        vector<Pt> out;
        for(auto& p:vertices(cuts,S)){
            bool included=false,excluded=false;
            int val=(S+w)*p[4];
            for(auto& t:trees){
                int z=0;
                for(int k=t.edges;k;k&=k-1)z+=raw[low(k)];
                z*=p[4];
                for(int i=0;i<4;i++)z+=t.row[i]*p[i];
                assert(z<=val);
                // The dummy edge and its physical parallel edge are distinct.
                if(t.edges&1){
                    int direct=max(h[0]-alpha-beta,-(origin==0?beta:alpha));
                    int real=z+p[4]*(direct-w);
                    if(real==val)excluded=true;
                    if(z==val)included=true;
                }else if(z==val)excluded=true;
                if(included&&excluded)break;
            }
            if(included&&excluded)out.push_back(p);
        }
        return out;
    }
};
struct FaceData {
    int U=0,offset=0;
    Frame frame;
    Rows ueq;
    Rows repr[15];
    explicit FaceData(const Candidate& pick){
        frame.h.fill(-1000);
        frame.alpha=pick.code[0];frame.beta=pick.code[1];
        frame.w=pick.code[2];frame.S=pick.S();
        U=pick.U();
        auto process=[&](int mask,int h,const Eq& x){
            for(auto [i,j]:slots[mask]){
                int k=slot(i,j);
                if(h>frame.h[k]){frame.h[k]=h;repr[k].clear();}
                if(h==frame.h[k])repr[k].push_back(x);
            }
        };
        int ref=0;
        for(int term:pick.tab.us)if(Tables::value(term,pick.d)==U){
            if(!ref)ref=term;
            else ueq.push_back(Tables::diff(term,ref));
        }
        assert(ref);
        for(auto [term,mask]:pick.tab.fs)
            process(mask,Tables::value(term,pick.d)-U,Tables::diff(term,ref));
        offset=pick.block.size;
        for(auto [mask,h]:pick.bridges){
            Eq x{};x[offset++]=1;
            process(mask,h,x);
        }
        assert(offset==14);
        Eq star{};star[offset++]=1;
        process(63,0,star);
        for(int j=0;j<15;j++)assert(!repr[j].empty());
    }
    void add_terms(Echelon& mat,int used,int size)const{
        for(auto& row:ueq)mat.add(row,size);
        for(int j=0;j<15;j++)if(used>>j&1){
            auto& rows=repr[j];
            for(int k=1;k<int(rows.size());k++){
                Eq x=rows[k];
                for(int l=0;l<offset;l++)x[l]-=rows[0][l];
                mat.add(x,size);
            }
        }
    }
    bool verify_f(const Candidate& c)const{
        ::a=frame.alpha;::b=frame.beta;::S=frame.S;::w=frame.w;
        for(int j=1;j<6;j++)for(int i=0;i<j;i++)
            hh[i][j]=hh[j][i]=frame.h[slot(i,j)];
        Point p={c.code[4],c.code[5],c.code[6],c.code[7],0,1};
        Fibre f;
        if(!relations(f,p))return false;
        Echelon mat;
        int dim=offset+4;
        add_terms(mat,f.used,dim);
        for(auto& x:f.eq){
            Eq v{};
            for(int i=0;i<4;i++)v[offset+i]=x[i];
            for(int i=0;i<15;i++)if(int q=x[4+i]){
                assert(abs(q)<1000000);
                for(int j=0;j<offset;j++)v[j]+=q*repr[i][0][j];
            }
            mat.add(v,dim);
        }
        assert(mat.rank<dim);
        return mat.rank==dim-1;
    }
    bool verify_lab(int origin,const Pt& p)const{
        // Real and thermal parallel edges are both kept until the cycle test.
        struct Link{int u,v,h;Eq row;};
        VecE e={frame.alpha*p[4],frame.beta*p[4],p[0],p[1],p[2],p[3]};
        vector<Link> edges;
        for(int j=1;j<6;j++)for(int i=0;i<j;i++){
            int t=slot(i,j);
            Eq v=repr[t][0];v[offset+i]--;v[offset+j]--;
            edges.push_back({i,j,frame.h[t]*p[4]-e[i]-e[j],v});
        }
        for(int j=0;j<6;j++)if(j!=origin){
            Eq v{};v[offset+j]--;
            edges.push_back({origin,j,-e[j],v});
        }
        Eq dummy{};dummy[offset+6]=1;
        edges.push_back({0,1,frame.w*p[4],dummy});
        Weights best{};
        int z[6][6]{};
        for(int i=0;i<6;i++)for(int j=0;j<6;j++)z[i][j]=-1000000000;
        for(auto& x:edges)z[x.u][x.v]=z[x.v][x.u]=max(z[x.u][x.v],x.h);
        for(int k=0;k<6;k++)for(int j=1;j<6;j++)for(int i=0;i<j;i++)
            z[i][j]=z[j][i]=max(z[i][j],min(z[i][k],z[k][j]));
        int used=0;
        for(int j=1;j<6;j++)for(int i=0;i<j;i++){
            int t=slot(i,j);
            best[t]=z[i][j];
            if(frame.h[t]*p[4]-e[i]-e[j]==best[t])used|=1<<t;
        }
        Echelon mat;
        int dim=offset+7;
        add_terms(mat,used,dim);
        for(int i=0;i<6;i++)if(e[i]==0){Eq v{};v[offset+i]=1;mat.add(v,dim);}
        sort(edges.begin(),edges.end(),[](auto& u,auto& v){return u.h>v.h;});
        UF components;
        int path[6][6]{},selected[6]{},count=0;
        for(int idx=0;idx<int(edges.size());idx++){
            auto& link=edges[idx];
            int i=link.u,j=link.v,k=components.find(i),l=components.find(j);
            if(k==l){
                for(int t=path[i][j];t;t&=t-1){
                    auto& found=edges[selected[low(t)]];
                    if(found.h!=link.h)continue;
                    Eq v=link.row;
                    for(int z=0;z<dim;z++)v[z]-=found.row[z];
                    mat.add(v,dim);
                }
            }else{
                for(int v=0;v<6;v++)if(components.find(v)==k)
                    for(int u=0;u<6;u++)if(components.find(u)==l)
                        path[v][u]=path[u][v]=path[v][i]|path[j][u]|(1<<count);
                components.link(i,j);
                selected[count++]=idx;
            }
        }
        assert(count==5&&mat.rank<dim);
        return mat.rank==dim-1;
    }
};
} // namespace th6
