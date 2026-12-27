#pragma once
#include "theta6_match.hpp"
#include "theta6_symmetry.hpp"
namespace th6 {
// First the measured exponents (larger first), then w,Q,c, block, its edge
// orders and sorted ordinary bridge labels. Absent entries are padded by zero.
using Code=array<int,27>;
inline int encode(int mask,int order){
    assert(order>=0&&order<256&&mask>0&&mask<63);
    return (mask<<8)|order;
}
inline void primitive(Code& row){
    int g=0;
    for(int j=0;j<19;j++)if(j!=8)g=gcd(g,row[j]);
    for(int j=19;j<27;j++)g=gcd(g,row[j]&255);
    assert(g>0);
    if(g==1)return;
    for(int j=0;j<19;j++)if(j!=8)row[j]/=g;
    for(int j=19;j<27;j++)if(row[j])row[j]=encode(row[j]>>8,(row[j]&255)/g);
}
struct Orbit {
    Code base{};
    vector<Perm> ties;
    void prepare(const Exterior& u,const Block& b,const VecD& d,const Catalog& data){
        base[0]=max(u.alpha,u.beta);base[1]=min(u.alpha,u.beta);
        base[2]=u.angle;base[3]=u.Q;
        copy(u.c.begin(),u.c.end(),base.begin()+4);
        sort(base.begin()+4,base.begin()+8);
        Arms pathcost;
        int q=0;
        for(int i=0;i<3;i++)for(int j=0;j<=int(b.arms[i].size());j++)pathcost[i].push_back(d[q++]);
        assert(q==b.size);
        Perm p=th6::perm(0);
        pair<Arms,Arms> best;
        do{
            bool ok=true;
            for(int i=2;i<6;i++)if(u.c[i-2]!=base[2+p[i]])ok=false;
            if(!ok)continue;
            for(int mark:{0,1}){
                if((mark?u.beta:u.alpha)!=base[0])continue;
                p[0]=mark;p[1]=1-mark;
                Arms x=b.arms,y=pathcost;
                for(auto& a:x)for(int& s:a)s=rename_mask(s,p);
                for(int k=0;k<2;k++){
                    if(tie(x[2],y[2])<tie(x[1],y[1])){x[2].swap(x[1]);y[2].swap(y[1]);}
                    auto here=make_pair(x,y);
                    if(ties.empty()||here<best){best=here;ties.clear();}
                    if(here==best)ties.push_back(p);
                    for(auto& v:x)reverse(v.begin(),v.end());
                    for(auto& v:y)reverse(v.begin(),v.end());
                }
            }
        }while(next_permutation(p.begin()+2,p.end()));
        assert(!ties.empty());
        auto it=lower_bound(data.begin(),data.end(),best.first);
        assert(it!=data.end()&&*it==best.first);
        base[8]=int(it-data.begin());
        int off=9;
        for(auto& part:best.second)for(int v:part)base[off++]=v;
        sort(ties.begin(),ties.end());ties.erase(unique(ties.begin(),ties.end()),ties.end());
    }
    Code finish(const Exterior& u,const Mat& left,const Mat& right)const{
        assert(!ties.empty()&&left.size()==4&&right.size()<=4);
        Code best{};
        for(auto& p:ties){
            Code tmp=base;
            int start=19;
            for(auto arm:{&left,&right}){
                int end=start;
                for(int mask:*arm)tmp[end++]=encode(rename_mask(mask,p),u.bound[mask]);
                sort(tmp.begin()+start,tmp.begin()+end);start+=4;
            }
            if(!best[2]||tmp<best)best=tmp;
        }
        primitive(best);
        return best;
    }
};
struct Candidate {
    Code code;
    Block block;
    Tables tab;
    VecD d{};
    vector<pair<int,int>> bridges;
    explicit Candidate(const Code& raw,const Catalog& data):code(raw),block(data.at(raw[8])),tab(block){
        for(int i=0;i<block.size;i++)d[i]=raw[9+i];
        for(int j=19;j<27;j++)if(raw[j])bridges.emplace_back(raw[j]>>8,raw[j]&255);
        assert(int(bridges.size())+block.size==14);
    }
    int S()const{return code[3]+accumulate(code.begin()+4,code.begin()+8,0);}
    int U()const{
        int a=0;
        for(int m:tab.us)a=max(a,Tables::value(m,d));
        return a;
    }
};
} // namespace th6
