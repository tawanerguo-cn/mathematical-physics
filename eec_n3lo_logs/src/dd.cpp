// Exact integer double description for Cayley supports.
#include <algorithm>
#include <array>
#include <numeric>
#include <cstdint>
#include <vector>
#include <climits>
#include <cstdlib>
using namespace std;
// Keep enough tight inequalities even for the optional, augmented C fan.
// Some six-particle graphs with two dressed loops need 21 lifted coordinates.
constexpr int D=24,B=192;
struct Ray {
    array<int,D> a{};
    array<uint64_t,B> z{};
    vector<int> h;
    void set(int j){z[j>>6]|=1ull<<(j&63);}
};
inline bool adjacent(const vector<Ray>&R,int i,int j,int nw,int d){
    int ind[B];uint64_t v[B];int k=0,c=0;
    for(int r=0;r<nw;r++){
        uint64_t x=R[i].z[r]&R[j].z[r];
        if(x){ind[k]=r;v[k]=x;k++;c+=__builtin_popcountll(x);}
    }
    if(c<d-2)return false;
    for(int r=0;r<(int)R.size();r++){
        if(r==i||r==j)continue;
        int t=0;
        for(;t<k;t++)if((~R[r].z[ind[t]])&v[t])break;
        if(t==k)return false;
    }
    return true;
}
inline int ip(const int *a,const int *b,int d){
    long long w=0;for(int l=0;l<d;l++)w+=(long long)a[l]*b[l];
    if(abs(w)>INT_MAX/2)throw 5;
    return (int)w;
}
#ifdef _WIN32
#define EXPORT extern "C" __declspec(dllexport)
#else
#define EXPORT extern "C"
#endif
EXPORT int eecdd(int m,int d,int*A,int*V,int*ids,int*dst,int nr,int*stats,int mode){
 try {
    if(d>D||m>64*B||d<1||m<d)return -1;
    vector<Ray> R(d);
    vector<int> K(m);iota(K.begin(),K.end(),0);
    for(int i=0;i<d;i++){
        for(int j=0;j<d;j++)if(i!=j)R[i].set(j);
        copy(V+i*d,V+(i+1)*d,R[i].a.begin());
        R[i].h.resize(m);
        for(int j=0;j<m;j++)R[i].h[j]=ip(A+j*d,R[i].a.data(),d);
        for(int j=0;j<d;j++)if(i==j?R[i].h[ids[j]]<=0:R[i].h[ids[j]]!=0)return -2;
    }
    const bool staged=mode>=10;
    mode%=10;
    int step=d,peak=d;
    while(true){
        int w=-1;long long best=LLONG_MAX;
        vector<int> active;
        int n=R.size();
        for(int j:K){
            int neg=0,pos=0;
            for(const auto&q:R){neg+=q.h[j]<0;pos+=q.h[j]>0;}
            if(!neg)continue;
            if(!pos)return -3;
            active.push_back(j);
            long long cost=(long long)neg*pos*(n+1)+neg;
            if(mode==1)cost=(long long)(neg+pos)*(n+1)+neg;
            if(mode==2)cost=(long long)pos*(n+1)+neg;
            if(mode==3)cost=(long long)(neg+pos)*(n+1)-neg;
            if(mode==4)cost=(long long)neg*pos*(n+1)-neg;
            // Rows are sorted by the last newly introduced Schwinger
            // variable. Resolve each prefix before cutting other facets.
            if(staged){
                int group=0;
                for(int r=3;r<d-4;++r)if(A[j*d+r])group=r;
                cost+=group*(1ll<<44);
            }
            if(cost<best){best=cost;w=j;}
        }
        if(w<0)break;
        K.swap(active);
        vector<int> neg,pos;vector<Ray> W;
        for(int i=0;i<n;i++){
            if(R[i].h[w]<0)neg.push_back(i);
            if(R[i].h[w]>0)pos.push_back(i);
        }
        int nw=(step+63)>>6;
        for(int i:neg)for(int j:pos){
            if(!adjacent(R,i,j,nw,d))continue;
            Ray r;
            long long p=R[j].h[w],q=-R[i].h[w],g=0,tmp[D];
            for(int k=0;k<d;k++){tmp[k]=p*R[i].a[k]+q*R[j].a[k];g=gcd(g,tmp[k]);}
            if(!g)return -4;
            for(int k=0;k<d;k++){
                if(abs(tmp[k]/g)>1000000)return -5;
                r.a[k]=tmp[k]/g;
            }
            for(int k=0;k<nw;k++)r.z[k]=R[i].z[k]&R[j].z[k];
            r.set(step);r.h.resize(m);
            for(int k:K){
                long long x=p*R[i].h[k]+q*R[j].h[k];
                if(x%g||abs(x/g)>INT_MAX/2)return -6;
                r.h[k]=x/g;
            }
            W.push_back(move(r));
            if((int)W.size()>15000)return -7;
        }
        for(auto&r:R)if(r.h[w]>=0){
            if(!r.h[w])r.set(step);
            W.push_back(move(r));
        }
        if(W.size()>15000)return -8;
        peak=max(peak,int(W.size()));step++;
        R.swap(W);
    }
    if(int(R.size())>nr)return -9;
    for(int i=0;i<int(R.size());i++){
        copy_n(R[i].a.begin(),d,dst+i*d);
        for(int j=0;j<m;j++)if(ip(A+j*d,R[i].a.data(),d)<0)return -10;
    }
    stats[0]=step;stats[1]=peak;
    return int(R.size());
 }catch(...){return -11;}
}
