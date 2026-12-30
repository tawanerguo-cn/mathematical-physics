#pragma once
namespace cones {
constexpr int D=32,B=4;
struct Ray{
    Rvec a{};
    uint64_t z[B]{};
};
using Walls=vector<Rvec>;
int dot(const Rvec& u,const Rvec& v){
    Z q=0;
    for(int i=0;i<K;i++)q+=Z(u[i])*v[i];
    assert(abs(q)<100000000);
    return q;
}
Rvec axis(int i){
    Rvec v{};v[i]=1;return v;
}
bool adjacent(const vector<Ray>& rays,int i,int j,uint64_t *face,int d){
    int count=0;
    for(int l=0;l<B;l++){
        face[l]=rays[i].z[l]&rays[j].z[l];
        count+=__builtin_popcountll(face[l]);
    }
    if(count<d-2)return false;
    for(int q=0;q<(int)rays.size();q++){
        if(q==i||q==j)continue;
        int k=0;
        for(;k<B;k++)if(face[k]&~rays[q].z[k])break;
        if(k==B)return false;
    }
    return true;
}
Z highwater=0,totalrays=0;
vector<Ray> dd(int d,Walls walls){
    assert(d<=K && walls.size()+d<=256);
    vector<Ray> rays(d);
    for(int i=0;i<d;i++){
        rays[i].a[i]=1;
        rays[i].z[0]=((1ULL<<d)-1)^(1ULL<<i);
    }
    int s=d;
    while(!walls.empty()){
        int n=rays.size();
        highwater=max(highwater,Z(n));
        int choose=-1;
        Z best=LLONG_MAX;
        vector<int> val;
        vector<int> cut(n);
        for(int p=0;p<(int)walls.size();p++){
            int pos=0,neg=0;
            for(int i=0;i<n;i++){
                int x=cut[i]=dot(walls[p],rays[i].a);
                pos+=x>0;neg+=x<0;
            }
            if(!neg){
                walls[p]=walls.back();walls.pop_back();p--;
                continue;
            }
            Z cost=Z(pos+neg)*(n+1)-neg;
            if(cost<best){
                choose=p;best=cost;val=cut;
            }
        }
        if(choose<0)break;
        vector<int> left,right;
        for(int i=0;i<n;i++){
            if(val[i]<0)left.push_back(i);
            if(val[i]>0)right.push_back(i);
        }
        vector<Ray> out;
        for(int i:left)for(int j:right){
            Ray v;
            if(!adjacent(rays,i,j,v.z,d))continue;
            Z num[K],g=0;
            for(int l=0;l<d;l++){
                num[l]=Z(val[j])*rays[i].a[l]-Z(val[i])*rays[j].a[l];
                g=gcd(num[l],g);
            }
            assert(g);
            for(int l=0;l<d;l++){
                assert(num[l]>=0&&num[l]/g<1000000);
                v.a[l]=num[l]/g;
            }
            v.z[s/64]|=1ULL<<(s%64);
            out.push_back(v);
        }
        for(int i=0;i<n;i++)if(val[i]>=0){
            if(!val[i])rays[i].z[s/64]|=1ULL<<(s%64);
            out.push_back(rays[i]);
        }
        walls[choose]=walls.back();walls.pop_back();s++;
        rays.swap(out);
    }
    totalrays+=rays.size();
    return rays;
}
}
using cones::axis;
using cones::dot;
Rvec operator+(Rvec x,const Rvec& y){for(int i=0;i<K;i++)x[i]+=y[i];return x;}
Rvec operator-(Rvec x,const Rvec& y){for(int i=0;i<K;i++)x[i]-=y[i];return x;}
