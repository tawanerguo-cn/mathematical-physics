// Tangent intersection test for the physical-label plane.
// Each DD row acts on six dc coordinates and a homogenizing coordinate.
namespace axis8 {
using V7=array<int,7>;
using Y=array<int,64>;
using Stats=array<Z,12>;
map<int,Stats> totals;
map<array<int,4>,Z> ranks;
map<array<int,4>,vector<int>> rankexamples;
int ix(int a,int b){return 8*min(a,b)+max(a,b);}
int dot(const V7& v,const V7& row){
    Z z=inner_product(v.begin(),v.end(),row.begin(),Z(0));
    assert(abs(z)<100000000);return int(z);
}
V7 difference(const V7& a,const V7& b,int sa,int sb){
    Z v[7],g=0;
    for(int i=0;i<7;i++){v[i]=Z(a[i])*sa-Z(b[i])*sb;g=gcd(g,v[i]);}
    V7 out;assert(g>0);
    for(int j=0;j<7;j++){
        assert(abs(v[j]/g)<1000000);out[j]=v[j]/g;
    }
    return out;
}
void pushrow(Rank& m,const V7& f){
    Row r{};copy(f.begin(),f.end(),r.begin());m.add(r,7);
}
V7 kernel(const vector<V7>& chosen,int skip){
    Rank mat;
    for(int j=0;j<7;j++)if(j!=skip)pushrow(mat,chosen[j]);
    assert(mat.rank==6);
    V7 x{};
    for(int k=6;k>=0;k--){
        int t=mat.rows[k][k];
        if(!t){x[k]=1;continue;}
        Z u=0;
        for(int j=k+1;j<7;j++)u+=Z(x[j])*mat.rows[k][j];
        if(!u)continue;
        Z g=gcd(u,Z(t));u/=g;t/=g;
        assert(abs(u)<1000000);x[k]=-u;
        for(int j=k+1;j<7;j++){
            assert(abs(Z(x[j])*t)<1000000);x[j]*=t;
        }
    }
    if(dot(x,chosen[skip])<0)for(int& v:x)v=-v;
    for(int j=0;j<7;j++)assert((j==skip?dot(x,chosen[j])>0:dot(x,chosen[j])==0));
    return x;
}
bool adjacent(const V7& p,const V7& q,const vector<V7>& rows){
    Rank r;
    for(const auto& x:rows)if(!dot(p,x)&&!dot(q,x)){
        pushrow(r,x);
        if(r.rank==5)return true;
    }
    return false;
}
vector<V7> vertices(const vector<V7>& rows){
    vector<V7> active,remaining;
    Rank r;
    for(auto &row:rows){
        int p=r.rank;if(p<7)pushrow(r,row);
        if(p<r.rank)active.push_back(row);else remaining.push_back(row);
    }
    assert(r.rank==7);
    vector<V7> old,keep;
    for(int j=0;j<7;j++)old.push_back(kernel(active,j));
    for(auto &row:remaining){
        vector<pair<V7,int>> neg,pos;
        keep.clear();
        for(const auto &v:old){
            int z=dot(v,row);
            if(z<0)neg.push_back({v,z});
            else{keep.push_back(v);if(z>0)pos.push_back({v,z});}
        }
        if(neg.empty())continue;
        for(auto &[p,k]:pos)for(auto &[q,l]:neg)if(adjacent(p,q,active))
            keep.push_back(difference(q,p,k,l));
        old.swap(keep);active.push_back(row);
        bool finite=false;
        for(auto &v:old)if(v[6]>0){finite=true;break;}
        if(!finite)return {};
    }
    vector<V7> out;
    for(auto &v:old)if(v[6]>0)out.push_back(v);
    return out;
}

struct Forest{
    array<int,6> src{},end{},der{};
};
vector<Forest> forests;
void enumerate(){
    int size=1;for(int i=0;i<6;i++)size*=7;
    for(int q=0;q<size;q++){
        int p[6],h=q;
        bool ok=true;
        for(int j=0;j<6;j++){p[j]=h%7;h/=7;if(p[j]==j)ok=false;}
        if(!ok)continue;
        Forest f;
        f.der.fill(-1);
        for(int i=0;i<6;i++){
            int j=i,count=0;
            while(p[j]!=6 && ++count<7)j=p[j];
            if(count>=7){ok=false;break;}
            if(p[i]!=6){
                f.src[i]=ix(i+2,p[i]+2);
                f.der[p[i]]++;
            }
            f.end[i]=j;
        }
        if(ok)forests.push_back(f);
    }
    assert(forests.size()==16807);
}
using HKey=array<unsigned char,34>;
using DualKey=array<signed char,64>;
struct Active{
    vector<pair<int,int>> terms;
};
map<HKey,Active> cache;
map<DualKey,vector<V7>> reusable;
Z live=0;
const Active& get_active(const HKey &key,const Y& h,const Weights& v){
    if(cache.size()>12000||live>3000000){cache.clear();live=0;}
    auto [it,fresh]=cache.try_emplace(key);
    if(!fresh)return it->second;
    int Q=v.f[3],W=v.f[4];
    for(int i=0;i<int(forests.size());i++){
        const auto& t=forests[i];
        int d=0;
        for(int j=0;j<6;j++)
            d+=h[t.src[j]]-(t.der[j]+1)*v.d[12+j];
        assert(d<=Q&&d+h[1]<=W);
        int flags=(d==Q?1:0)|(d+h[1]==W?2:0);
        for(int j=0;j<6;j++){
            int a=d+h[ix(1,j+2)]+h[ix(0,t.end[j]+2)]-v.d[12+j];
            assert(a<=W);
            if(a==W)flags|=4<<j;
        }
        if(flags){it->second.terms.push_back({i,flags});live++;}
    }
    return it->second;
}
struct Cone{
    Y h{},dh{};
    HKey key{};
    int da,db;
    void prepare(const Frame& frame,const Weights& v,const D& dd){
        for(int j=0;j<12;j++)for(int k=0;k<frame.size[j];k++){
            int i=frame.used[j][k];
            if(h[i]<v.d[j]){h[i]=v.d[j];dh[i]=dd[j];}
            else if(h[i]==v.d[j])dh[i]=max(dh[i],dd[j]);
        }
        int u=0;
        for(int i=0;i<8;i++)for(int j=i+1;j<8;j++)key[u++]=h[ix(i,j)];
        for(int j=0;j<6;j++)key[u++]=v.d[12+j];
        assert(u==34);
    }
    DualKey signature(){
        DualKey d{};copy(key.begin(),key.end(),d.begin());
        int t=34;
        for(int i=0;i<8;i++)for(int j=i+1;j<8;j++)d[t++]=dh[ix(i,j)];
        d[t++]=da;d[t++]=db;
        assert(t==64);return d;
    }

    vector<V7> intersect(const Frame& frame,const Weights& v,const D& dd){
        vector<V7> rows;
        V7 den{};den[6]=1;rows.push_back(den);
        for(int j=0;j<6;j++){
            int limit=v.d[12+j]==0?0:-999;
            for(int a=0;a<2;a++){
                int i=ix(a,j+2);
                if(h[i]-v.d[12+j]==v.f[1+a])limit=max(limit,dh[i]-(a?db:da));
            }
            if(limit>-999){
                V7 b{};b[j]=1;b[6]=-limit;rows.push_back(b);
            }
        }
        map<array<int,6>,int> merged;
        bool impossible=false;
        auto add=[&](array<int,6> row,int bound){
            if(row==array<int,6>{}){
                if(bound<0)impossible=true;
                return;
            }
            auto [it,ok]=merged.try_emplace(row,bound);
            if(!ok)it->second=min(it->second,bound);
        };
        auto &act=get_active(key,h,v);
        for(auto [i,flags]:act.terms){
            const Forest &g=forests[i];
            int d=0;
            for(int j:g.src)d+=dh[j];
            if(flags&1)add(g.der,-2*(da+db)-d);
            if(flags&2)add(g.der,-(da+db)-d-dh[1]);
            for(int j=0;j<6;j++)if(flags&(4<<j)){
                auto r=g.der;r[j]++;
                add(r,-(da+db)-d-dh[ix(1,j+2)]-dh[ix(0,g.end[j]+2)]);
            }
            if(impossible)return {};
        }
        for(auto &[p,b]:merged){
            V7 row{};copy(p.begin(),p.end(),row.begin());row[6]=b;rows.push_back(row);
        }
        vector<V7> hits;
        for(auto &a:vertices(rows)){
            int k=a[6],largest=1;
            D w{};
            for(int j=0;j<18;j++){
                w[j]=j<12?dd[j]*k:a[j-12];
                largest=max(largest,abs(w[j]));
            }
            int factor=64*largest+1;
            for(int j=0;j<18;j++)w[j]+=v.d[j]*factor;
            auto y=frame.faces(w);
            int cd=accumulate(a.begin(),a.begin()+6,0);
            F need={0,v.f[1]*factor+da*k,v.f[2]*factor+db*k,
                v.f[3]*factor-2*(da+db)*k-cd,v.f[4]*factor-(da+db)*k-cd};
            for(int j=0;j<5;j++)assert(y[j]<=need[j]);
            if(y==need)hits.push_back(a);
        }
        return hits;
    }
    const vector<V7>& feasible(const Frame& frame,const Weights& v,const D& dd){
        prepare(frame,v,dd);
        auto k=signature();
        auto [it,found]=reusable.try_emplace(k);
        if(found)it->second=intersect(frame,v,dd);
        return it->second;
    }
};

bool endpoint(int m,const Frame& graph,const Weights& a,const Weights& b,Stats& s,int full){
    bool success=true;
    s[2]++;
    for(int sign:{1,-1}){
        int da=sign*(b.f[1]-a.f[1]),db=sign*(b.f[2]-a.f[2]);
        if((!a.f[1]&&da<0)||(!a.f[2]&&db<0)){s[3]++;continue;}
        D dx{};
        for(int i=0;i<12;i++)dx[i]=sign*(b.d[i]-a.d[i]);
        Cone test;
        test.da=da;test.db=db;
        const auto& valid=test.feasible(graph,a,dx);
        if(valid.empty()){s[4]++;continue;}
        s[5]++;
        for(const auto &v:valid){
            int k=v[6],z=1;
            Weights vec;
            for(int j=0;j<18;j++){
                vec.d[j]=j<12?dx[j]*k:v[j-12];
                z=max(z,abs(vec.d[j]));
            }
            int scale=64*z+1;
            for(int j=0;j<18;j++)vec.d[j]+=scale*a.d[j];
            vec.f=graph.faces(vec.d);
            assert(vec.f[0]==0 && vec.f[1]==a.f[1]*scale+da*k && vec.f[2]==a.f[2]*scale+db*k);
            assert(vec.f[4]==vec.f[1]+vec.f[2]+vec.f[3]+scale);
            CommonFace face(graph,vec);
            int mode=face.test(m,false);
            array<int,4> bucket{m,mode,face.basis.rank,sign};
            if(ranks[bucket]++==0){
                auto &row=rankexamples[bucket];
                for(int t:graph.masks)row.push_back(t);
                for(auto &p:{a,b}){
                    row.push_back(p.f[1]);row.push_back(p.f[2]);
                    for(int t:p.d)row.push_back(t);
                }
                for(int t:v)row.push_back(t);
                row.push_back(scale);
            }
            s[6]++;s[7]+=full;
            if(mode!=4){
                s[8]++;
                if(mode==6){s[9]++;success=false;}
            }
        }
    }
    return success;
}
void pair_test(int m,const Frame& graph,const Weights& a,const Weights& b,int full){
    auto &s=totals[m];
    s[0]++;s[1]+=full;
    if(!endpoint(m,graph,a,b,s,full)){
        s[10]++;
        if(!endpoint(m,graph,b,a,s,full)){
            s[11]++;
            if(s[11]<3){
                cerr<<"unresolved "<<m;
                for(int j:graph.masks)cerr<<" "<<j;
                cerr<<"\n";
            }
        }
    }
}
void report(){
    for(auto &[m,v]:totals){
        cout<<"A "<<m;
        for(auto x:v)cout<<" "<<x;
        cout<<"\n";
    }
    for(auto &[p,n]:ranks){
        cout<<"B";
        for(auto x:p)cout<<" "<<x;
        cout<<" "<<n<<"\n";
        cout<<"J";for(auto x:p)cout<<" "<<x;
        for(auto x:rankexamples[p])cout<<" "<<x;
        cout<<"\n";
    }
}
}
