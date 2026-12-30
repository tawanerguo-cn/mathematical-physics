// Test every projected colourless lab pole on the original f fan.
#include <fstream>
#include <sstream>
#include <tuple>
#include <string>
#include <climits>
#include <cstdlib>
#include <numeric>
#include <unordered_map>
#include <cstdio>
#include <iterator>
#include "field.hpp"
using Pairs=vector<pair<int,int>>;
using Tree=vector<int>;
using Vec=vector<int>;
constexpr int NEG=-1000,BIT=1<<N;
int n,m,r;
int e[N],z[N][N],mx[BIT],hh[N][N],w,a,b,S;
using Key=array<signed char,25>;
using Slot=pair<int,int>;
struct Lab{
    array<int,BIT> val;
    int w,a,b,S;
    Lab(){
        int u[2*N]={};
        int mark[N]={};
        int t=0;
        for(int i=0;i<n;i++){
            int best=NEG;
            for(int j=0;j<i;j++)best=max(best,z[i][j]);
            if(i)t+=best;
        }
        w=z[0][1];
        a=e[0];b=e[1];
        S=t-w+2*accumulate(e+2,e+n,0);
        for(int l=0;l<=m;l++){
            val[l]=1000;
            for(int i=0;i<n;i++)if(l>>i&1)
                for(int j=0;j<i;j++)if(l>>j&1)
                    val[l]=min(val[l],e[i]+e[j]+z[i][j]);
        }
    }
};
vector<Lab> profiles;
vector<vector<pair<int,int>>> slots;
vector<array<int,22>> perm;
long long evaluated=0;
int hdr(int i,int j){
    if(i<j)swap(i,j);
    return 4+(i*(i-1))/2+j;
}
void readlabs(istream& in){
    int np;
    in>>n>>np;
    assert(n>=4&&n<=7);
    m=(1<<n)-1;
    r=n-2;
    for(int i=0;i<np;i++){
        for(int j=0;j<n;j++)in>>e[j];
        for(int j=0;j<n;j++)for(int k=0;k<n;k++)in>>z[j][k];
        profiles.emplace_back();
    }
    slots.resize(m+1);
    for(int l=1;l<=m;l++)
        for(int i=0;i<n;i++)if(l>>i&1)
            for(int j=0;j<i;j++)if(l>>j&1)slots[l].emplace_back(i,j);
}
Key shape_key(const Lab& lab,const Tree& v){
    Key key{};
    a=key[0]=lab.a;b=key[1]=lab.b;w=key[2]=lab.w;S=key[3]=lab.S;
    for(int i=0;i<n;i++)for(int j=0;j<i;j++)hh[i][j]=hh[j][i]=NEG;
    for(auto M:v){
        int d=lab.val[M];
        for(auto [i,j]:slots[M])if(d>hh[i][j])hh[i][j]=hh[j][i]=d;
    }
    for(int i=0;i<n;i++)for(int j=0;j<i;j++)key.at(hdr(i,j))=(hh[i][j]==NEG?-100:hh[i][j]);
    return key;
}
bool prefilter(){
    int zeros=0,tot=0;
    for(int i=2;i<n;i++){
        int x=max({0,hh[0][i]-a,hh[1][i]-b});
        zeros+=(x==0);
        tot+=x;
    }
    return zeros>=2&&tot<=S;
}
struct KeyHash{
    size_t operator()(const Key& x)const{
        uint64_t k=0;
        for(int v:x)k=k*137+v+101;
        return k^(k>>30);
    }
};

// For S fixed, the D and W inequalities cut out a bounded polytope in
// c_i. At least two c_i vanish on a moving pole (section 24), so the
// polytope to be clipped has dimension at most three.
constexpr int K=32;
using Rvec=array<int,K>;
struct Exact {
    int rank=0;
    Rvec rows[K]{};
    bool add(Rvec u,int d){
        assert(d<=K);
        for(int i=0;i<d;i++)if(u[i]){
            if(!rows[i][i]){
                rows[i]=u;rank++;return true;
            }
            int x=u[i],y=rows[i][i];
            int g=gcd(x,y);x/=g;y/=g;
            Z h=0;
            Z t[K];
            u[i]=0;
            for(int j=i+1;j<d;j++){
                assert(abs(u[j])<1000000000&&abs(rows[i][j])<1000000000);
                t[j]=Z(y)*u[j]-Z(x)*rows[i][j];
                h=gcd(h,t[j]);
            }
            if(h==0)return false;
            for(int j=i+1;j<d;j++){
                assert(abs(t[j]/h)<1000000000);
                u[j]=int(t[j]/h);
            }
        }
        return false;
    }
};
using Coeff=array<int,6>;
struct Forest{
    int to[N]{},root[N]{};
    Coeff l{};
};
vector<Forest> forests;
void enum_forests(int i,Forest f){
    if(i<n){
        for(int j=2;j<=n;j++){
            int k=j==n?1:j;
            if(i==k)continue;
            f.to[i]=k;
            enum_forests(i+1,f);
        }
    }else{
        f.l.fill(1);
        for(int j=2;j<n;j++){
            int l=j,steps=0;
            while(f.to[l]!=1){
                if(steps++>=r)return;
                l=f.to[l];
            }
            f.root[j]=l;
            if(f.to[j]!=1)f.l[f.to[j]-2]--;
        }
        forests.push_back(f);
    }
}
struct Plane {
    Coeff k{};
    int c;
};
using XY=array<int,4>;
struct Cut {
    XY row;
    int at(const XY& v)const {
        Z s=0;
        for(int j=0;j<4;j++)s+=Z(v[j])*row[j];
        assert(abs(s)<100000000);
        return int(s);
    }
};
void clip(vector<XY>& vs,vector<Cut>& faces,const Cut& cut,int dim){
    int lo=0,hi=0;
    vector<int> g;
    for(auto &v:vs){
        int q=cut.at(v);g.push_back(q);
        lo=min(lo,q);hi=max(hi,q);
    }
    if(!hi)return;
    vector<XY> dest;
    for(int i=0;i<(int)vs.size();i++)if(g[i]<=0)dest.push_back(vs[i]);
    if(lo<0){
        for(int i=0;i<(int)vs.size();i++)if(g[i]<0)
        for(int j=0;j<(int)vs.size();j++)if(g[j]>0){
            if(dim>=2){
                int hit=0;
                XY first{};
                for(const auto& q:faces)if(!q.at(vs[i])&&!q.at(vs[j])){
                    if(!hit){hit=1;first=q.row;}
                    else if(dim==3){
                        for(int x=0;x<3;x++)for(int y=0;y<x;y++)
                            if(q.row[x]*first[y]!=q.row[y]*first[x])hit=2;
                    }
                    if(hit==dim-1)break;
                }
                if(hit<dim-1)continue;
            }
            XY point{};
            Z gcd0=0,temp[4];
            for(int k=0;k<4;k++){
                temp[k]=Z(g[j])*vs[i][k]-Z(g[i])*vs[j][k];
                gcd0=gcd(gcd0,temp[k]);
            }
            assert(gcd0>0);
            for(int k=0;k<4;k++){
                assert(abs(temp[k]/gcd0)<1000000);
                point[k]=int(temp[k]/gcd0);
            }
            if(find(dest.begin(),dest.end(),point)==dest.end())dest.push_back(point);
        }
    }
    vs.swap(dest);
    faces.push_back(cut);
}
vector<Plane> constraints(){
    map<Coeff,int> out;
    auto emit=[&](const Coeff& c,int val){
        auto [it,ok]=out.try_emplace(c,val);
        if(!ok&&val>it->second)it->second=val;
    };
    for(const auto& f:forests){
        int base=-S;
        for(int i=2;i<n;i++)if(f.to[i]!=1)base+=hh[i][f.to[i]];
        if(base<NEG/2)continue;
        emit(f.l,base);
        for(int i=2;i<n;i++){
            int score=base+hh[1][i]+hh[0][f.root[i]]-a-b-w;
            if(score<NEG/2)continue;
            auto k=f.l;
            k[i-2]--;
            emit(k,score);
        }
    }
    vector<Plane> ret;
    for(auto& [v,z]:out)ret.push_back({v,z});
    return ret;
}
using Point=array<int,6>; // c_2,...,c_(n-1), empty slots, common denominator
set<Point> vertices(){
    if(hh[0][1]>a+b+w)return {};
    Coeff lower{};
    vector<int> zeros;
    int free_sum=S;
    for(int i=0;i<r;i++){
        int u=max({0,hh[0][i+2]-a,hh[1][i+2]-b});
        lower[i]=u;free_sum-=u;
        if(!u)zeros.push_back(i);
    }
    if(free_sum<0||zeros.size()<2)return {};
    set<Point> out;
    auto cons=constraints();
    for(int left:zeros)for(int right:zeros)if(left<right){
        vector<int> indices;
        for(int i=0;i<r;i++)if(i!=left&&i!=right)indices.push_back(i);
        int d=indices.size();
        assert(d<=3);
        vector<Cut> faces;
        vector<XY> vs(1,XY{0,0,0,1});
        Cut sum{{0,0,0,-free_sum}};
        for(int j=0;j<d;j++){
            Cut c{};c.row[j]=-1;faces.push_back(c);
            sum.row[j]=1;
            if(free_sum){
                XY x{0,0,0,1};x[j]=free_sum;vs.push_back(x);
            }
        }
        faces.push_back(sum);
        for(auto &v:cons){
            Cut t{};
            for(int j=0;j<d;j++)t.row[j]=v.k[indices[j]];
            t.row[3]=v.c+inner_product(lower.begin(),lower.begin()+r,v.k.begin(),0);
            int top=*max_element(t.row.begin(),t.row.begin()+3);
            if(t.row[3]+max(0,top)*free_sum<=0)continue;
            clip(vs,faces,t,d);
            if(vs.empty())break;
        }
        for(const auto& u:vs){
            Point p{};p[5]=u[3];
            for(int j=0;j<r;j++)p[j]=u[3]*lower[j];
            for(int j=0;j<d;j++)p[indices[j]]+=u[j];
            out.insert(p);
        }
    }
    return out;
}
int var(int i,int j){return r+hdr(i,j)-4;}
struct Fibre {
    Point p;
    vector<Rvec> eq;
    int used=0;
};
bool relations(Fibre& out,const Point& p){
    out.p=p;
    int d=r+n*(n-1)/2;
    Exact mat;
    int denom=p[5];
    int sumc=accumulate(p.begin(),p.begin()+r,0);
    auto keep=[&](const Rvec& q){
        for(int i=r;i<d;i++)if(q[i])out.used|=1<<(i-r);
    };
    auto tie=[&](const Rvec& row,const Rvec& ref){
        Rvec v{};
        for(int i=0;i<d;i++)v[i]=row[i]-ref[i];
        mat.add(v,d);
    };
    for(int i=0;i<r;i++)if(!p[i]){
        Rvec z{};z[i]=1;
        mat.add(z,d);
    }
    for(int mark=0;mark<2;mark++){
        int val=mark==0?a:b;
        Rvec first{};
        bool found=(val==0);
        for(int i=2;i<n;i++)if((hh[mark][i]-val)*denom==p[i-2]){
            Rvec z{};z[i-2]=-1;z[var(mark,i)]=1;
            keep(z);
            if(!found){found=true;first=z;}
            else tie(z,first);
        }
        if(!found)return false;
    }
    Rvec D{},W{};
    bool haveD=false,haveW=false;
    for(const auto& f:forests){
        int val=sumc-S*denom;
        for(int i=2;i<n;i++)if(f.to[i]!=1)val+=hh[i][f.to[i]]*denom-p[f.to[i]-2];
        assert(val<=0);
        Rvec row{};
        auto form=[&](){
            for(int i=2;i<n;i++)if(f.to[i]!=1){
                row[f.to[i]-2]--;
                row[var(i,f.to[i])]++;
            }
        };
        bool built=false;
        if(val==0){
            form();built=true;keep(row);
            if(haveD)tie(row,D);
            else{D=row;haveD=true;}
        }
        if(val==0&&hh[0][1]==a+b+w){
            Rvec q=row;
            q[var(0,1)]++;
            keep(q);
            if(haveW)tie(q,W);
            else{W=q;haveW=true;}
        }
        for(int i=2;i<n;i++){
            int score=val+(hh[1][i]+hh[0][f.root[i]]-a-b-w)*denom-p[i-2];
            assert(score<=0);
            if(score!=0)continue;
            if(!built){form();built=true;}
            Rvec q=row;
            q[i-2]--;
            q[var(1,i)]++;
            q[var(0,f.root[i])]++;
            keep(q);
            if(haveW)tie(q,W);
            else{W=q;haveW=true;}
        }
    }
    if(!haveD||!haveW)return false;
    for(int j=0;j<d;j++)if(mat.rows[j][j])out.eq.push_back(mat.rows[j]);
    return true;
}
vector<Fibre> fibre(){
    auto vs=vertices();
    vector<Fibre> out;
    for(const auto& p:vs){
        Fibre t;
        if(relations(t,p))out.push_back(move(t));
    }
    return out;
}
bool match(const Fibre& f,const Tree& masks,const Lab& lab){
    int rep[K];
    fill(rep,rep+K,-1);
    int d=r+masks.size();
    Exact mat;
    for(int t=0;t<(int)masks.size();t++){
        int l=masks[t],v=lab.val[l];
        bool used=false;
        for(auto [i,j]:slots[l]){
            int q=var(i,j);
            if(hh[i][j]!=v||!(f.used>>(q-r)&1))continue;
            used=true;
            if(rep[q]<0)rep[q]=r+t;
            else{
                Rvec a{};a[rep[q]]=1;a[r+t]=-1;
                mat.add(a,d);
            }
        }
        if(!used)return false;
    }
    for(auto& v:f.eq){
        Rvec row{};
        for(int i=0;i<r;i++)row[i]=v[i];
        for(int i=r;i<r+n*(n-1)/2;i++)if(v[i]){
            assert(rep[i]>=0);
            row[rep[i]]+=v[i];
        }
        mat.add(row,d);
    }
    assert(mat.rank<d);
    return mat.rank==d-1;
}

#ifndef FIBRE_LIBRARY
int main(int argc,char**argv){
    ios::sync_with_stdio(false);
    cin.tie(nullptr);
    readlabs(cin);
    enum_forests(2,Forest{});
    assert((forests.size()==array<int,6>{0,1,3,16,125,1296}[r]));
    ifstream f(argv[1]);
    assert(argc==2&&f.good());
    string type;
    int id;
    Tree arms(2*r);
    unordered_map<Key,vector<Fibre>,KeyHash> table;
    Z count=0,cnt=0,warm=0,kept=0;
    while(f>>type>>id){
        if(type=="X"){
            count++;
            for(int& q:arms)f>>q;
            const auto& lab=profiles.at(id);
            auto key=shape_key(lab,arms);
            if(!prefilter())continue;
            cnt++;
            auto [it,newkey]=table.try_emplace(key);
            if(newkey)it->second=fibre();
            if(it->second.empty())continue;
            Tree masks;
            set_union(arms.begin(),arms.begin()+r,arms.begin()+r,arms.end(),back_inserter(masks));
            for(const auto& t:it->second){
                warm++;
                if(!match(t,masks,lab))continue;
                kept++;
                cout<<"X "<<id;
                for(int q:arms)cout<<' '<<q;
                for(int q:t.p)cout<<' '<<q;
                cout<<"\n";
            }
        }else{
            assert(type=="S");
            int u;
            for(int i=0;i<4;i++)f>>u;
            if(id%20==0)cerr<<"profile "<<id<<" "<<count<<" keys "<<table.size()<<" "<<warm<<" keep "<<kept<<endl;
        }
    }
    cout<<"S "<<n<<" "<<count<<" "<<cnt<<" "<<table.size()<<" "<<warm<<" "<<kept<<endl;
    cerr<<"n="<<n<<" examined "<<count<<" prefiltered "<<cnt<<" unique h "<<table.size()<<" warm "<<warm<<" kept "<<kept<<endl;
}
#endif
