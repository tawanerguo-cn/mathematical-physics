// Evaluate the polynomial shift graph on an integer grid. No floating arithmetic.
#include <gmp.h>
#include <iostream>
#include <fstream>
#include <vector>
#include <array>
#include <algorithm>
#include <string>
#include <cassert>
#include <ctime>
using namespace std;
struct Z {
    mpz_t x;
    Z(){mpz_init(x);} Z(const Z&v){mpz_init_set(x,v.x);}
    Z(Z&&v)noexcept{mpz_init(x);mpz_swap(x,v.x);}
    Z&operator=(const Z&v){mpz_set(x,v.x);return *this;}
    Z&operator=(Z&&v)noexcept{mpz_swap(x,v.x);return *this;}
    ~Z(){mpz_clear(x);}
    bool nz()const{return mpz_sgn(x)!=0;}
    void set(long v){mpz_set_si(x,v);}
    void add(const Z&v,long c){
        if(c>0)mpz_addmul_ui(x,v.x,c);else if(c<0)mpz_submul_ui(x,v.x,-c);
    }
};
struct Fac {int m,s,n;};
template<int n> struct Wt {
    Fac t[n];
    void read(istream&in){for(auto&v:t)in>>v.m>>v.s>>v.n;}
    void eval(int h,Z &r)const{
        r.set(1);
        for(auto v:t)for(int j=0;j<v.n;j++)mpz_mul_si(r.x,r.x,v.m*h+v.s+j);
    }
};
struct Aux{int k,l,a,b;Wt<5> f;};
struct Term{int h,l;Z c;};
struct Projection{int tag;Wt<3> f;vector<Term> c; int low=999,high=0;};
struct Op{int src,sg,a,b,c,d;vector<Aux> ex;vector<Projection> out;vector<int> release;};
struct Entry{int i,j,p,l,c;};
using Poly=vector<Z>;using State=array<Poly,9>;
struct Job{
    int n,nt,nr,deg,height,nm;
    vector<Entry> matrix;
    vector<Op> ops;
    void read(istream&in){
        in>>n>>nt>>nr>>deg>>height>>nm;
        assert(n<300000 && height<256 && deg<300);
        matrix.resize(nm); for(auto &m:matrix)in>>m.i>>m.j>>m.p>>m.l>>m.c;
        vector<int> last(n);ops.resize(n);
        for(int i=0;i<n;i++){
            auto&s=ops[i];int m;
            in>>s.src>>s.sg>>s.a>>s.b>>s.c>>s.d>>m;
            last[i]=i;if(s.src>=0)last.at(s.src)=i;
            s.ex.resize(m);
            for(auto &p:s.ex){in>>p.k>>p.l>>p.a>>p.b;p.f.read(in);last.at(p.k)=i;}
        }
        for(int i=0;i<n;i++)ops[last[i]].release.push_back(i);
        for(int i=0;i<nt;i++){
            int k,nc;in>>k;Projection t;
            in>>t.tag;t.f.read(in);in>>nc;t.c.resize(nc);
            for(auto&v:t.c){
                string c;in>>v.h>>v.l>>c;
                if(mpz_set_str(v.c.x,c.c_str(),10))throw 1;
                t.low=min(t.low,v.l);t.high=max(t.high,v.l);
            }
            ops[k].out.push_back(std::move(t));
        }
        if(!in)throw 2;
    }
    vector<Z> evaluate(int h)const{
        vector<State> work(n);
        int length=height+1;
        vector<Z> out(nr*9*length);
        vector<Z> powers(deg+1);powers[0].set(1);
        for(int i=1;i<=deg;i++)mpz_mul_si(powers[i].x,powers[i-1].x,h);
        long mat[9][9][2]={};
        for(auto m:matrix){
            long val=m.c;
            for(int j=0;j<m.p;j++)val*=h;
            mat[m.i][m.j][m.l]+=val;
        }
        struct El{int j;long a,b;};
        vector<El> sparse[9];
        for(int i=0;i<9;i++)for(int j=0;j<9;j++)if(i!=j && (mat[i][j][0]||mat[i][j][1]))
            sparse[i].push_back({j,mat[i][j][0],mat[i][j][1]});
        Z wt,v;
        for(int k=0;k<n;k++){
            auto&s=ops[k];auto&D=work[k];
            if(s.src==-1){int j=k==0?3:6;D[j].resize(1);D[j][0].set(1);}
            else{
                const auto &U=work[s.src];
                const int g=s.sg;
                for(int i=0;i<9;i++){
                    int m=U[i].size();if(!m)continue;
                    long a=s.a+s.b*h+g*mat[i][i][0],b=s.c+s.d*h+g*mat[i][i][1];
                    if((int)D[i].size()<m+1)D[i].resize(m+1);
                    for(int l=0;l<m;l++)if(U[i][l].nz()){
                        D[i][l].add(U[i][l],a-g*l);
                        D[i][l+1].add(U[i][l],b+g*l);
                    }
                    if(g)for(auto e:sparse[i]){
                        auto&r=D[e.j];if((int)r.size()<m+1)r.resize(m+1);
                        for(int l=0;l<m;l++)if(U[i][l].nz()){
                            r[l].add(U[i][l],g*e.a);
                            r[l+1].add(U[i][l],g*e.b);
                        }
                    }
                }
                for(auto&e:s.ex){
                    e.f.eval(h,wt);if(!wt.nz())continue;
                    for(int i=6;i<9;i++){
                        auto&w=work[e.k][i];int m=w.size();
                        if((int)D[i].size()<m+e.l+1)D[i].resize(m+e.l+1);
                        for(int l=0;l<m;l++)if(w[l].nz()){
                            mpz_mul(v.x,w[l].x,wt.x);
                            D[i][l+e.l].add(v,e.a);
                            D[i][l+e.l+1].add(v,e.b);
                        }
                    }
                }
                for(auto&r:D)while(!r.empty()&&!r.back().nz())r.pop_back();
            }
            for(auto &p:s.out){
                p.f.eval(h,wt);if(!wt.nz())continue;
                vector<Z> fac(p.high-p.low+1);
                for(auto&e:p.c)mpz_addmul(fac[e.l-p.low].x,e.c.x,powers.at(e.h).x);
                for(int l=p.low;l<=p.high;l++){
                    auto&z=fac[l-p.low];if(!z.nz())continue;
                    mpz_mul(z.x,z.x,wt.x);
                    for(int i=0;i<9;i++){
                        auto&Y=D[i];if(Y.empty())continue;
                        assert(l+(int)Y.size()<=length);
                        int start=(p.tag*9+i)*length+l;
                        for(int j=0;j<(int)Y.size();j++)if(Y[j].nz())mpz_addmul(out[start+j].x,Y[j].x,z.x);
                    }
                }
            }
            for(int i:s.release)for(auto&x:work[i])Poly().swap(x);
        }
        return out;
    }
};
int main(int argc,char**argv){
    if(argc<3)return 1;
    ifstream ip(argv[1]);if(!ip)return 2;
    Job job;job.read(ip);
    int n=job.deg+1,lo=-n/2;
    auto begin=clock();
    if(argc>3){
        auto a=job.evaluate(lo);
        cout<<"One exact value in "<<double(clock()-begin)/CLOCKS_PER_SEC<<" seconds, "<<n+2<<" requested."<<endl;
        return 0;
    }
    vector<vector<Z>> values;
    for(int i=0;i<n+2;i++){
        values.push_back(job.evaluate(lo+i));
        if(i%10==0||i==n+1)cout<<i+1<<'/'<<n+2<<" values in "<<double(clock()-begin)/CLOCKS_PER_SEC<<" seconds"<<endl;
    }
    ofstream op(argv[2]);if(!op)return 3;
    vector<Z> a(n+2),v(n+2);Z t,fac;
    for(int k=0;k<(int)values[0].size();k++){
        bool nz=false;
        for(int i=0;i<n+2;i++){a[i]=values[i][k];nz|=a[i].nz();}
        if(!nz)continue;
        fac.set(1);
        for(int i=0;i<n+2;i++){
            if(i>1)mpz_mul_ui(fac.x,fac.x,i);
            if(i>=n&&a[i].nz()){cerr<<"degree bound exceeded"<<endl;return 4;}
            if(!mpz_divisible_p(a[i].x,fac.x))return 5;
            mpz_divexact(a[i].x,a[i].x,fac.x);
            for(int j=n+1;j>i+1;j--)mpz_sub(a[j].x,a[j].x,a[j-1].x);
            mpz_mul(t.x,a[i].x,fac.x);mpz_sub(a[i+1<n+2?i+1:i].x,a[i+1<n+2?i+1:i].x,t.x);
        }
        for(auto&x:v)x.set(0);
        for(int i=n-1;i>=0;i--){
            for(int j=n-1-i;j>=0;j--){
                mpz_mul_si(v[j].x,v[j].x,-lo-i);
                if(j)mpz_add(v[j].x,v[j].x,v[j-1].x);
                else mpz_add(v[j].x,v[j].x,a[i].x);
            }
        }
        int l=k%(job.height+1),j=k/(job.height+1);
        op<<j/9<<' '<<j%9<<' '<<l;
        while(!v.empty()&&!v.back().nz())v.pop_back();
        for(auto &x:v){
            string s(mpz_sizeinbase(x.x,10)+3,'\0');mpz_get_str(&s[0],10,x.x);op<<' '<<s.c_str();
        }
        op<<'\n';v.resize(n+2);
    }
    cout<<"Interpolation checked at two additional points."<<endl;
    return 0;
}
