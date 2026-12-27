#pragma once
// All rooted trees and all labelled single cycles with their attachments.
#define FIBRE_LIBRARY
#include "fibre.cpp"
#include <functional>
#include <ctime>
#include <cstdint>
#include <unordered_set>
#ifdef NDEBUG
#error "assertions must stay enabled"
#endif
namespace ring7 {
using Byte=unsigned char;
using Height=array<Byte,24>;
using MaskList=vector<int>;
constexpr int Size=8;
using Order=array<Byte,Size+1>; // d[8] is the maximum
using Bounds=array<Byte,29>; // k, then upper bounds on d_i+d_j-M
struct Interval {int i,j,mask;};
struct Cycle {
    MaskList parts;
    vector<Interval> terms;
    int k()const{return int(parts.size())+1;}
};
struct Side {
    MaskList bridges;
    int cycle;
};
vector<Cycle> cycles;
vector<Side> lefts,rights;
vector<vector<int>> sides_for;
vector<MaskList> tree_cache[BIT];
const vector<MaskList>& tree_list(int u){
    auto& out=tree_cache[u];
    if(!out.empty())return out;
    if(!(u&(u-1))){out.emplace_back();return out;}
    for(int l=(u-1)&u;l;l=(l-1)&u)if(l&(u&-u))
        for(const auto& x:tree_list(l))for(const auto& y:tree_list(l^u)){
            MaskList v=x;
            v.insert(v.end(),y.begin(),y.end());
            if(u!=m)v.push_back(u);
            sort(v.begin(),v.end());
            out.push_back(v);
        }
    sort(out.begin(),out.end());
    assert(adjacent_find(out.begin(),out.end())==out.end());
    return out;
}
void add_cycle(const MaskList& groups,int rest){
    int k=int(groups.size())+1;
    int whole=m^rest;
    if(k<3||groups.front()>groups.back()||__builtin_popcount(whole)<3)return;
    int id=int(cycles.size());
    Cycle c;
    c.parts=groups;
    for(int i=0;i<k-1;i++){
        int u=0;
        for(int j=i+1;j<k;j++){
            u|=groups[j-1];
            if(u&(u-1))c.terms.push_back({i,j,u});
        }
    }
    assert(c.terms.size()>=2&&k<=n+1);
    cycles.push_back(move(c));
    sides_for.emplace_back();
    MaskList sub;
    int proxy=whole&-whole;
    function<void(int)> visit=[&](int pos){
        if(pos<k-1){
            for(const auto& v:tree_list(groups[pos])){
                size_t old=sub.size();
                sub.insert(sub.end(),v.begin(),v.end());
                visit(pos+1);
                sub.resize(old);
            }
            return;
        }
        for(const auto& v:tree_list(rest|proxy)){
            MaskList u=sub;
            for(int mask:v)if(mask!=(rest|proxy))u.push_back((mask&proxy)?mask|whole:mask);
            if(rest)u.push_back(whole);
            sort(u.begin(),u.end());
            assert(int(u.size())==n+1-k);
            assert(adjacent_find(u.begin(),u.end())==u.end());
            sides_for.back().push_back(int(rights.size()));
            rights.push_back({move(u),id});
        }
    };
    visit(0);
}
void enumerate(MaskList& groups,int rest){
    add_cycle(groups,rest);
    for(int s=rest;s;s=(s-1)&rest){
        groups.push_back(s);
        enumerate(groups,rest^s);
        groups.pop_back();
    }
}
void make_sides(){
    for(const auto& v:tree_list(m))lefts.push_back({v,-1});
    MaskList parts;
    enumerate(parts,m);
    assert((n==7&&lefts.size()==10395&&cycles.size()==47208&&rights.size()==167580)
        || (n==6&&lefts.size()==945&&cycles.size()==4636&&rights.size()==11070));
}
struct Hash {
    template<class T>size_t operator()(const T& q)const{
        uint64_t h=0;
        for(auto x:q)h=(h*65599)^uint64_t(x);
        return size_t(h^(h>>29));
    }
};
// Integer chambers of a simple cycle, including ties of maxima.
struct Chamber {
    int k,lim[Size][Size]{};
    int hi=0,cut=0,top=0;
    Order v{};
    vector<Order> ans;
    bool locked(){
        Exact mat;
        for(int i=0;i<k;i++){
            if(i!=cut&&v[i]==top){
                Rvec row{};
                row[i]++;row[cut]--;mat.add(row,k);
            }
            for(int j=0;j<i;j++)if(v[i]+v[j]-top==lim[i][j]){
                Rvec row{};
                row[i]++;row[j]++;row[cut]--;mat.add(row,k);
            }
        }
        return mat.rank==k;
    }
    void next(int i){
        if(i==k){
            if(locked()){v[Size]=Byte(top);ans.push_back(v);}
            return;
        }
        if(i<0||i>=Size)abort();
        if(i==cut){next(i+1);return;}
        int lower=(i&&i<cut)?v[i-1]:0;
        int upper=min(lim[i][cut],i<cut?top-1:int(v[i-1]));
        for(int j=0;j<i;j++)upper=min(upper,lim[i][j]+top-v[j]);
        for(int x=lower;x<=upper;x++){
            bool hit=(x==top);
            for(int j=0;j<k&&!hit;j++)if(i!=j){
                int need=lim[i][j]+top-x;
                hit=(j<i||j==cut)?(need==v[j]):(need>=0&&need<=top);
            }
            if(hit){v[i]=Byte(x);next(i+1);}
        }
    }
    vector<Order> solve(const Bounds& caps){
        k=caps[0];
        int pos=1;
        for(int i=0;i<k;i++)for(int j=0;j<i;j++){
            int t=lim[i][j]=lim[j][i]=caps[pos++];
            if(t<100)hi=max(hi,t);
        }
        for(top=0;top<=2*hi;top++)for(cut=0;cut<k;cut++){
            v[cut]=Byte(top);
            next(0);
        }
        return move(ans);
    }
};
unordered_map<Bounds,vector<Order>,Hash> solved;
const vector<Order>& lookup(const Cycle& c,const Lab& q){
    Bounds caps;caps.fill(100);
    caps[0]=Byte(c.k());
    for(auto [i,j,u]:c.terms){
        assert(q.val[u]<10);
        caps[1+j*(j-1)/2+i]=Byte(q.val[u]);
    }
    auto [it,created]=solved.try_emplace(caps);
    if(created)it->second=Chamber{}.solve(caps);
    return it->second;
}
using Set=uint32_t;
inline int pair_id(int i,int j){return hdr(i,j)-4;}
Set pairs_of[BIT],minima[BIT],thermal;
int cap[24],one[24],two[24],nl;
void setup(const Lab& q){
    nl=n*(n-1)/2;
    a=q.a;b=q.b;S=q.S;w=q.w;
    thermal=0;
    for(int j=1;j<n;j++)for(int i=0;i<j;i++){
        int t=pair_id(i,j);
        one[t]=i;two[t]=j;
        cap[t]=e[i]+e[j]+z[i][j];
        if(!i&&z[i][j]==-e[j])thermal|=1u<<t;
    }
    for(int l=1;l<=m;l++){
        pairs_of[l]=minima[l]=0;
        for(auto [i,j]:slots[l]){
            int k=pair_id(i,j);
            pairs_of[l]|=1u<<k;
            if(cap[k]==q.val[l])minima[l]|=1u<<k;
        }
    }
}
inline void paint(Height& h,int l,int x){
    if(x<=0)return;
    for(Set u=pairs_of[l];u;u&=u-1){
        int i=__builtin_ctz(u);
        if(h[i]<x)h[i]=Byte(x);
    }
}
inline Height bridge_heights(const Side& side,const Lab& q){
    Height h{};
    for(int l:side.bridges)paint(h,l,q.val[l]);
    return h;
}
inline Height join(const Height& l,const Height& r0){
    Height out{};
    for(int i=0;i<24;i++)out[i]=max(l[i],r0[i]);
    return out;
}
inline Set tight(const Height& h){
    Set t=0;
    for(int i=0;i<nl;i++)if(h[i]==cap[i])t|=1u<<i;
    return t;
}
inline int possible(const Height& h){
    int bits=0;
    for(int i=2;i<n;i++)
        if(h[pair_id(i,0)]<=a&&h[pair_id(i,1)]<=b)bits|=1<<i;
    return bits;
}
inline void load(const Height& h){
    for(int k=0;k<nl;k++)hh[one[k]][two[k]]=hh[two[k]][one[k]]=h[k];
}
using Profile=array<Word,N+1>;
vector<Profile> inputs;
void read(){
    int number;
    cin>>n>>number;
    assert(n==6||n==7);
    m=(1<<n)-1;r=n-2;
    slots.resize(m+1);
    for(int l=1;l<=m;l++)
        for(int i=0;i<n;i++)if(l>>i&1)
            for(int j=0;j<i;j++)if(l>>j&1)slots[l].emplace_back(i,j);
    inputs.resize(number);
    for(auto& p:inputs)for(int j=0;j<=n;j++)for(int i=0;i<n;i++)cin>>p[j][i];
    assert(cin.good());
    make_sides();
    enum_forests(2,Forest{});
}
} // namespace ring7
