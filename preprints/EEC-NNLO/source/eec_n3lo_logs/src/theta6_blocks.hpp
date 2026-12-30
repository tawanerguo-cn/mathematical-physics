#pragma once
#include "theta6_family.hpp"
namespace th6 {
using Arms=array<Mat,3>;
struct Term {
    int gap;   // incidence mask of the two or three deleted edges
    int group; // 0,1,2 for a same-branch interval, 3 for a three-way cut
    int mask;  // labels on the unrooted side
};
struct Block {
    Arms arms;
    int size=0,whole=0;
    int arm[3]{},path_of[10]{};
    vector<Term> terms;
    explicit Block(const Arms& p):arms(p){
        for(auto& a:p)for(int u:a){
            assert(!(u&whole));
            whole|=u;
        }
        assert(ones(whole)>=3);
        int origin=0;
        for(int i=0;i<int(p[0].size());i++)if(!p[0][i])origin=i;
        int ind[3][10]{},prefix[3][10]{};
        for(int k=0;k<3;k++)for(int j=0;j<=int(p[k].size());j++){
            assert(size<10);
            path_of[size]=k;
            arm[k]|=ind[k][j]=1<<size++;
            if(j)prefix[k][j]=prefix[k][j-1]|p[k][j-1];
            for(int i=0;i<j;i++){
                int mask=prefix[k][j]^prefix[k][i];
                if(k==0&&i<=origin&&origin<j)mask^=whole;
                if(ones(mask)>=2)terms.push_back({ind[k][i]|ind[k][j],k,mask});
            }
        }
        for(int i=0;i<=int(p[0].size());i++)
            for(int j=0;j<=int(p[1].size());j++)
                for(int k=0;k<=int(p[2].size());k++){
                    int mask=prefix[0][i]|prefix[1][j]|prefix[2][k];
                    if(i>origin)mask^=whole;
                    if(ones(mask)>=2)terms.push_back({ind[0][i]|ind[1][j]|ind[2][k],3,mask});
                }
    }
};
inline Arms canonical(Arms p){
    if(p[2]<p[1])p[1].swap(p[2]);
    Arms rev=p;
    for(auto& a:rev)reverse(a.begin(),a.end());
    if(rev[2]<rev[1])rev[1].swap(rev[2]);
    return min(p,rev);
}
void generate_blocks(Mat& seq,int remain,vector<Arms>& out){
    int l=int(seq.size());
    if(l>=2&&ones(all^remain)>=3){
        for(int j=0;j<=l;j++)for(int k=j;k<=l;k++)for(int i=0;i<=j;i++){
            Arms p;
            p[0].assign(seq.begin(),seq.begin()+j);
            p[0].insert(p[0].begin()+i,0);
            p[1].assign(seq.begin()+j,seq.begin()+k);
            p[2].assign(seq.begin()+k,seq.end());
            if(p[2]<p[1])continue;
            if(canonical(p)==p)out.push_back(move(p));
        }
    }
    for(int x=remain;x;x=(x-1)&remain){
        seq.push_back(x);
        generate_blocks(seq,remain^x,out);
        seq.pop_back();
    }
}
inline vector<Arms> blocks(){
    Mat seq;vector<Arms> out;
    generate_blocks(seq,all,out);
    sort(out.begin(),out.end());
    assert(adjacent_find(out.begin(),out.end())==out.end());
    return out;
}
} // namespace th6
