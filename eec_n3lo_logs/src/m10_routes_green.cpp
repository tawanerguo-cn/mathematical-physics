// Positive Green contacts from the original virtual two-forests of §119.

#if defined(__GNUC__)
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wreturn-type"
#pragma GCC diagnostic ignored "-Wcpp"
#endif
#define M10_CONTACTS
#include "m10_routes.cpp"
#if defined(__GNUC__)
#pragma GCC diagnostic pop
#endif
#undef main
namespace m10 {
using Heights=array<Byte,28>;
map<tuple<int,int,Heights>,long long> spread;
void save(const Full& k,int mask,int extra){
    Merit m;m.init(k,mask);
    int n=m.n,idx[8]{1,0},a=2,b=5,j=-1;
    for(int l=2;l<n;l++){
        if(!m.order[l])idx[a++]=l;
        else if(!m.at[0][l]||!m.at[1][l])idx[4]=j=l;
        else idx[b++]=l;
    }
    assert(a==4&&b==n&&j>=0);
    int raw[8][8]{};
    for(auto [q,d,t]:m.terms)if(d>0){
        for(int u=q;u;u&=u-1)for(int v=u&(u-1);v;v&=v-1){
            int x=low(u),y=low(v);raw[x][y]=raw[y][x]=max(raw[x][y],d);
        }
    }
    Heights h{};int cnt=0;
    for(int x=0;x<n;x++)for(int y=0;y<x;y++)h[cnt++]=raw[idx[x]][idx[y]];
    spread[{n,extra,h}]++;
}
void contacts(){
    ifstream f("routes",ios::binary);
    auto get=[&](int n){
        unsigned long long t=0;
        for(int i=0;i<n;i++){int a=f.get();assert(a>=0);t|=1ULL*a<<(8*i);}
        return t;
    };
    int count=get(4);
    for(int i=0;i<count;i++){
        Full k;f.read((char*)k.data(),54);get(8);
        int a=get(1);
        for(int j=0;j<a;j++)save(k,get(6)&16383,0);
        int x=get(1);
        for(int j=0;j<x;j++)save(k,get(3)&16383,1);
    }
    assert(f.peek()==EOF);
    for(auto&[key,freq]:spread){
        auto [n,extra,h]=key;
        cout<<n<<" "<<extra<<" ";
        int count=n*(n-1)/2;
        for(int i=0;i<count;i++)cout<<int(h[i]);
        cout<<" "<<freq<<"\n";
    }
}
}
int main(){
    m10::contacts();
}
