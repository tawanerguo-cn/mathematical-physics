// Independent 16-gamma Wick expansion with all 15!! pairings per relative permutation.
#include <array>
#include <cstdio>
#include <unordered_map>
#include <algorithm>
#include <cstdint>
using namespace std;
int partner_[16], metric_[16], calls;
unordered_map<unsigned,int> counts;
inline void record(int sgn) {
    ++calls;
    unsigned seen=0, key=0;
    for(int i=0;i<16;i+=2) {
        if((seen>>i)&1)continue;
        int j=partner_[i];
        while(j&1) {
            seen|=1u<<j;
            j=metric_[j];
            seen|=1u<<j;
            j=partner_[j];
        }
        seen|=1u<<j;
        key=key*64+(i/2)*8+j/2;
    }
    int loops=0;
    for(int i=1;i<16;i+=2) {
        if((seen>>i)&1)continue;
        ++loops;
        int j=i;
        do {
            seen|=1u<<j;
            j=metric_[j];
            seen|=1u<<j;
            j=partner_[j];
        } while(j!=i);
    }
    counts[(key<<3)|loops]+=sgn;
}
void wick(unsigned bits,int sgn) {
    if(!bits){record(sgn);return;}
    int i=__builtin_ctz(bits);bits&=bits-1;
    for(unsigned t=bits;t;t&=t-1) {
        int j=__builtin_ctz(t);
        partner_[i]=j;partner_[j]=i;
        wick(bits^(1u<<j),sgn);
        sgn=-sgn;
    }
}
int main(){
    array<int,4> v{0,1,2,3};
    do {
        for(int i=0;i<4;i++) {
            int a=2*v[i]+1,b=9+2*i;
            metric_[a]=b;metric_[b]=a;
        }
        counts.clear();calls=0;
        wick(65535,1);
        if(calls!=2027025)return 1;
        for(auto item:counts) {
            if(item.second)printf("%d%d%d%d %u %d\n",v[0],v[1],v[2],v[3],item.first,item.second);
        }
    }while(next_permutation(v.begin(),v.end()));
}
