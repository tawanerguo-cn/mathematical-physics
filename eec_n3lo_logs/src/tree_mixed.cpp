// The Python driver prepends the original §85 graph and face definitions.
// In a pair we put the single marker first, higher m first for two singles.
#ifdef NDEBUG
#error "Keep every exact-arithmetic assertion"
#endif
namespace mixed8 {
using Kind=array<int,3>; // m(single), m(second), 1 for opposite singles, 2 for double
using Cell=array<int,7>; // kind, common shape, dimension, projected plane, both ends
using Measures=array<Z,2>;
map<Cell,Measures> bins;
map<Cell,vector<U>> sample;
map<Kind,Measures> pairs;
map<Kind,Measures> products;
map<array<int,8>,Measures> differences;
map<Kind,array<Z,8>> tangents;
map<array<int,7>,Z> directions;
map<array<int,7>,vector<Z>> examples0;
int slope(const Weights& x){
    return 1+2*(x.f[1]+x.f[2])+x.f[3]+accumulate(x.d.begin()+12,x.d.end(),0);
}
Row times(Row u,int n){
    for(int i=0;i<20;i++)u[i]*=n;
    return u;
}
// In the full parameter space check all linear equations of the specified plane.
bool inside(CommonFace& f,const Weights& x,const Weights& y){
    int rank=f.basis.rank;
    Row p{},q{},w=unit(19);
    f.mark(0,63,true,&p);
    f.mark(1,63,true,&q);
    assert(f.basis.rank==rank);
    int da=y.f[1]-x.f[1],db=y.f[2]-x.f[2];
    assert(abs(da)==1||abs(db)==1);
    Row t=da?times(p-times(w,x.f[1]),da):times(q-times(w,x.f[2]),db);
    if(f.raised(p-times(w,x.f[1])-times(t,da)))return false;
    if(f.raised(q-times(w,x.f[2])-times(t,db)))return false;
    auto score=f.dQ+f.sum_c+f.energy+f.energy+w;
    if(f.raised(score-times(w,slope(x))-times(t,slope(y)-slope(x))))return false;
    if(f.raised(unit(18)))return false;
    for(int h=0;h<12;h++)
        if(f.raised(unit(h)-times(w,x.d[h])-times(t,y.d[h]-x.d[h])))return false;
    return true;
}
int info(const Frame& frame,const Weights& x,const Weights& y){
    auto v=x+y;
    if(frame.faces(v.d)!=v.f)return 0;
    CommonFace f(frame,v);
    int dim=20-f.basis.rank;
    bool ok=inside(f,x,y);
    assert(dim>2||ok);
    return ok?dim:-dim;
}

using axis8::V7;
map<pair<axis8::DualKey,int>,vector<V7>> cache8;
struct MixedCone : axis8::Cone {
    int dm=0;
    const vector<V7>& solve(const Frame& frame,const Weights& x,const D& dx){
        using namespace axis8;
        prepare(frame,x,dx);
        auto [it,fresh]=cache8.try_emplace(make_pair(signature(),dm));
        auto& out=it->second;
        if(!fresh)return out;
        vector<V7> rows;
        V7 unit_den{};unit_den[6]=1;rows.push_back(unit_den);
        for(int i=0;i<6;i++){
            int lower=x.d[i+12]?-1000:0;
            for(int a=0;a<2;a++){
                int k=ix(a,i+2);
                if(h[k]-x.d[i+12]==x.f[1+a])lower=max(lower,dh[k]-(a?db:da));
            }
            if(lower>-1000){
                V7 row{};row[i]=1;row[6]=-lower;
                rows.push_back(row);
            }
        }
        // For each D or W term the pair of slope labels adds dm to
        // the upper bounds of (85.10). Retain all winners for rechecking.
        map<array<int,6>,int> bounds;
        bool valid=true;
        auto impose=[&](const array<int,6>& v,int cap){
            if(v==array<int,6>{}){if(cap<0)valid=false;return;}
            auto [j,created]=bounds.try_emplace(v,cap);
            if(!created)j->second=min(j->second,cap);
        };
        for(auto [id,flags]:get_active(key,h,x).terms){
            const auto& g=axis8::forests[id];
            int D=dm-2*(da+db);
            for(int k:g.src)D-=dh[k];
            if(flags&1)impose(g.der,D);
            int W=D+da+db;
            if(flags&2)impose(g.der,W-dh[1]);
            for(int z=0;z<6;z++)if(flags&(4<<z)){
                auto v=g.der;v[z]++;
                impose(v,W-dh[ix(1,z+2)]-dh[ix(0,g.end[z]+2)]);
            }
            if(!valid)return out;
        }
        for(auto& [v,b]:bounds){
            V7 f{};copy(v.begin(),v.end(),f.begin());f[6]=b;
            rows.push_back(f);
        }
        for(const V7& v:vertices(rows)){
            int den=v[6],scale=0;
            Weights loc=point(frame,x,dx,v,scale);
            int dc=accumulate(v.begin(),v.begin()+6,0);
            F want={0,scale*x.f[1]+da*den,scale*x.f[2]+db*den,
                    scale*x.f[3]+(dm-2*(da+db))*den-dc,scale*x.f[4]+(dm-da-db)*den-dc};
            for(int i=0;i<5;i++)assert(loc.f[i]<=want[i]);
            if(loc.f==want)out.push_back(v);
        }
        return out;
    }
    Weights point(const Frame& frame,const Weights& x,const D& dx,const V7& v,int& scale){
        Weights y;
        int hi=1;
        for(int j=0;j<18;j++){
            y.d[j]=j<12?dx[j]*v[6]:v[j-12];
            hi=max(hi,abs(y.d[j]));
        }
        scale=64*hi+1;
        for(int j=0;j<18;j++)y.d[j]+=scale*x.d[j];
        y.f=frame.faces(y.d);
        return y;
    }
};
bool endpoint(const Frame& frame,const Kind& g,const Weights& x,
              const Weights& y,U a,U b,int side){
    bool ok=false;
    auto &tot=tangents[g];
    tot[0]++;
    for(int sign:{1,-1}){
        MixedCone t;
        t.dm=sign*(slope(y)-slope(x));
        t.da=sign*(y.f[1]-x.f[1]);t.db=sign*(y.f[2]-x.f[2]);
        if((!x.f[1]&&t.da<0)||(!x.f[2]&&t.db<0)){tot[1]++;continue;}
        D dx{};
        for(int j=0;j<12;j++)dx[j]=sign*(y.d[j]-x.d[j]);
        auto& ans=t.solve(frame,x,dx);
        if(ans.empty()){tot[2]++;continue;}
        tot[3]++;
        for(auto& v:ans){
            tot[4]++;
            int scale;
            Weights loc=t.point(frame,x,dx,v,scale);
            assert(loc.f[0]==0&&loc.f[1]==scale*x.f[1]+t.da*v[6]);
            assert(loc.f[2]==scale*x.f[2]+t.db*v[6]);
            assert(loc.f[4]-loc.f[3]-loc.f[1]-loc.f[2]==scale);
            assert(slope(loc)+scale-1==scale*slope(x)+t.dm*v[6]);
            CommonFace face(frame,loc);
            int dim=20-face.basis.rank;
            bool hit=inside(face,x,y);
            assert(dim>=2&&(dim>2||hit));
            if(hit){tot[5]++;ok=true;}
            array<int,7> key{g[0],g[1],g[2],side,sign,dim,int(hit)};
            if(directions[key]++==0){
                auto &row=examples0[key];
                for(int m:frame.masks)row.push_back(m);
                row.push_back(a);row.push_back(b);
                for(int e:v)row.push_back(e);
                row.push_back(scale);
            }
        }
    }
    if(ok)tot[6+side]++;
    return ok;
}

void scan(size_t j,size_t k){
    U graph=items[j].first;
    int full=720/(graph&1023);
    Frame frame(graph);
    vector<Weights> a;
    int mult[16][4]{};
    for(size_t i=j;i<k;i++){
        auto v=items[i].second;
        auto d=coords(v);
        auto f=frame.faces(d);
        auto [R,A,B,Q,W]=f;
        assert(R==0&&W==Q+A+B+1&&A+2*B==marker(v));
        a.push_back({d,f});
        assert(slope(a.back())==slope_of(v));
        mult[slope_of(v)][marker(v)]++;
    }
    for(int m:{8,9,10,11,14})for(int n:{8,9,10,11,14})if(m!=n){
        auto tally=[&](int kind,int number){
            if(!number)return;
            auto &v=products[{m,n,kind}];
            v[0]+=number;
            v[1]+=number*full;
        };
        if(m>n)tally(1,mult[m][1]*mult[n][2]+mult[m][2]*mult[n][1]);
        tally(2,(mult[m][1]+mult[m][2])*mult[n][3]);
    }
    for(int i=0;i<int(a.size());i++)for(int h=0;h<i;h++){
        U u=items[j+i].second,v=items[j+h].second;
        if(slope_of(u)==slope_of(v)){
            assert(marker(u)!=marker(v)||!equal(a[i].d.begin(),a[i].d.begin()+12,a[h].d.begin()));
            continue;
        }
        if(marker(u)==marker(v))continue;
        int p=i,q=h;
        if(marker(u)==3 || (marker(v)!=3&&slope_of(u)<slope_of(v))){
            swap(u,v);swap(p,q);
        }
        assert(marker(u)!=3);
        Kind g{slope_of(u),slope_of(v),marker(v)==3?2:1};
        pairs[g][0]++;pairs[g][1]+=full;
        int f=info(frame,a[p],a[q]);
        int both=f>0?3:0;
        if(f>0){
            assert(g[2]==2);
            array<int,8> shape{};
            for(int e=0;e<18;e++){
                int h=a[q].d[e]-a[p].d[e];
                if(h)shape[(e>=12?2:0)+(h<0)]++;
                shape[4]=max(shape[4],abs(h));
                if(e<12&&h){
                    int mask=frame.masks[e];
                    int tag=a[p].f[1]?1:0;
                    if(mask>>tag&1)shape[5]++;
                    if(mask>>(1-tag)&1)shape[6]++;
                    if(__builtin_popcount(mask)==2)shape[7]++;
                }
            }
            auto& num=differences[shape];num[0]++;num[1]+=full;
        }
        if(f<=0&&endpoint(frame,g,a[p],a[q],u,v,0)){
            both=1;
            if(endpoint(frame,g,a[q],a[p],v,u,1))both=3;
        }
        Cell cell{g[0],g[1],g[2],f!=0,abs(f),f>0,both};
        auto& b=bins[cell];
        b[0]++;b[1]+=full;
        vector<U> row;
        for(int b:frame.masks)row.push_back(b);
        row.push_back(u);row.push_back(v);
        auto [it,fresh]=sample.try_emplace(cell,row);
        if(!fresh&&row<it->second)it->second=row;
    }
}
template<class Data> void write(const Data& d){for(auto v:d)cout<<" "<<v;}
void run(){
    init();setup();collect(cin);
    axis8::enumerate();
    for(size_t j=0,k;j<items.size();j=k){
        k=j+1;
        while(k<items.size()&&items[k].first==items[j].first)k++;
        scan(j,k);
    }
    assert(products==pairs);
    for(auto &[c,b]:differences){cout<<"D";write(c);write(b);cout<<"\n";}
    for(auto &[c,b]:pairs){cout<<"C";write(c);write(b);cout<<"\n";}
    for(auto &[c,b]:bins){cout<<"F";write(c);write(b);write(sample[c]);cout<<"\n";}
    for(auto &[c,b]:tangents){cout<<"T";write(c);write(b);cout<<"\n";}
    for(auto &[c,b]:directions){cout<<"P";write(c);cout<<" "<<b;write(examples0[c]);cout<<"\n";}
}
} // namespace mixed8
int main(){
    ios::sync_with_stdio(false);cin.tie(nullptr);
    mixed8::run();
    assert(cout.good());
    return 0;
}

