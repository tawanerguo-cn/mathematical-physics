// Coefficients in h are interpolated exactly, with independent columns in L.
// The graph contains only additions and multiplications by polynomials in h,L.
#define main rb14_other_main
#include "v20rb14_integer.cpp"
#undef main
#include <climits>
struct Arc {int src,wt;};
struct DagOp {vector<Arc> terms; vector<int> release; vector<int> outs;};
struct Seed {int v,d,l;Z coef;};
struct Atom {int l;long small=0;Z coef;};
struct Col {
    Poly row; int lo=1,hi=0;
    void ensure(int a,int b){
        if((int)row.size()<=b)row.resize(b+1);
        if(lo>hi){lo=a;hi=b;}else{lo=min(lo,a);hi=max(hi,b);}
    }
    void clear(){
        for(int j=lo;j<=hi;j++)row[j].set(0);
        lo=1;hi=0;
    }
    void compact(){
        while(lo<=hi&&!row[lo].nz())lo++;
        while(lo<=hi&&!row[hi].nz())hi--;
    }
};
struct Dag {
    int nl,no,nf,nr,nt,deg,height;
    int nbuf;
    vector<int> slot;
    vector<vector<Seed>> seeds;
    vector<vector<Atom>> coeff;
    vector<vector<Z>> powers;
    vector<DagOp> op;
    void read(istream&in){
        in>>nl>>no>>nf>>nr>>nt>>deg>>height;
        if(!in||nl<=0||nr<=0||deg>350||height>400||nt>100)throw 1;
        int n=deg+3;
        for(int i=0;i<n;i++){
            int h=i-(deg+1)/2;
            vector<Z> v(deg+1);
            v[0].set(1);
            for(int j=1;j<=deg;j++)mpz_mul_si(v[j].x,v[j-1].x,h);
            powers.push_back(move(v));
        }
        coeff.resize(nf*n);
        for(int k=0;k<nf;k++){
            int m;in>>m;
            for(int j=0;j<m;j++){
                int d,l;string str;in>>d>>l>>str;
                Z c;if(mpz_set_str(c.x,str.c_str(),10))throw 2;
                for(int i=0;i<n;i++){
                    auto&v=coeff[i*nf+k];
                    if(v.empty()||v.back().l!=l){
                        // Lexicographic monomials may have the same L degree nonconsecutively.
                        auto it=find_if(v.begin(),v.end(),[l](auto&q){return q.l==l;});
                        if(it==v.end()){v.push_back(Atom());v.back().l=l;}
                        else{mpz_addmul(it->coef.x,c.x,powers[i].at(d).x);continue;}
                    }
                    mpz_addmul(v.back().coef.x,c.x,powers[i].at(d).x);
                }
            }
        }
        for(auto&row:coeff)for(auto&a:row)
            if(mpz_fits_slong_p(a.coef.x))a.small=mpz_get_si(a.coef.x);
        op.resize(nl+no);
        vector<int> last(nl+no);
        for(int k=0;k<nl+no;k++){
            last[k]=k;
            if(k<nl)continue;
            int m;in>>m;op[k].terms.resize(m);
            for(auto&q:op[k].terms){
                in>>q.src>>q.wt;
                if(!(0<=q.src&&q.src<k&&0<=q.wt&&q.wt<nf))throw 3;
                last[q.src]=k;
            }
        }
        for(int k=0;k<nl+no;k++)op[last[k]].release.push_back(k);
        // All seed rows exist at the start. Reuse their storage, and that of
        // later intermediates, immediately after the final incoming edge.
        slot.resize(nl+no);nbuf=nl;
        vector<int> freeList;
        for(int k=0;k<nl+no;k++){
            if(k<nl)slot[k]=k;
            else if(freeList.empty())slot[k]=nbuf++;
            else{slot[k]=freeList.back();freeList.pop_back();}
            for(int u:op[k].release)freeList.push_back(slot[u]);
        }
        for(int k=0;k<nr;k++){
            int j;in>>j;
            op.at(j).outs.push_back(k);
        }
        seeds.resize(nt);
        for(int k=0;k<nl;k++){
            int m;in>>m;
            for(int i=0;i<m;i++){
                int j,l,r;string s;
                in>>j>>l>>r>>s;
                Seed w;w.v=k;w.d=j;w.l=l;
                if(mpz_set_str(w.coef.x,s.c_str(),10))throw 4;
                seeds.at(r).push_back(move(w));
            }
        }
        if(!in)throw 5;
    }
    Poly eval(int tag,int i,vector<Col>&buf){
        const auto&p=powers[i];
        for(const auto&v:seeds[tag]){
            auto&w=buf[v.v];w.ensure(v.l,v.l);
            mpz_addmul(w.row[v.l].x,p.at(v.d).x,v.coef.x);
        }
        Poly ans(nr*(height+1));
        for(int k=0;k<nl+no;k++){
            auto&v=buf[slot[k]];auto&s=op[k];
            for(auto&q:s.terms){
                auto&u=buf[slot[q.src]];if(u.lo>u.hi)continue;
                for(const auto&a:coeff[i*nf+q.wt]){
                    const auto&t=a.coef;if(!t.nz())continue;
                    v.ensure(u.lo+a.l,u.hi+a.l);
                    if(a.small==1){
                        for(int j=u.lo;j<=u.hi;j++)if(u.row[j].nz()){
                            auto&dst=v.row[j+a.l];
                            mpz_add(dst.x,dst.x,u.row[j].x);
                        }
                    }else if(a.small==-1){
                        for(int j=u.lo;j<=u.hi;j++)if(u.row[j].nz()){
                            auto&dst=v.row[j+a.l];
                            mpz_sub(dst.x,dst.x,u.row[j].x);
                        }
                    }else if(a.small&&a.small!=LONG_MIN){
                        for(int j=u.lo;j<=u.hi;j++)if(u.row[j].nz())
                            v.row[j+a.l].add(u.row[j],a.small);
                    }else{
                        for(int j=u.lo;j<=u.hi;j++)if(u.row[j].nz())
                            mpz_addmul(v.row[j+a.l].x,u.row[j].x,t.x);
                    }
                }
            }
            v.compact();
            for(int r:s.outs){
                if(v.hi>height&&v.lo<=v.hi)throw 8;
                for(int j=v.lo;j<=v.hi;j++)ans[r*(height+1)+j]=v.row[j];
            }
            for(int u:s.release)buf[slot[u]].clear();
        }
        return ans;
    }
    void solve(int tag,ostream&out,bool probe){
        int n=deg+1,lo=-n/2;
        vector<Col> buf(nbuf);
        vector<Poly> vals;
        for(int i=0;i<n+2;i++){
            vals.push_back(eval(tag,i,buf));
            if(probe&&i==2)return;
        }
        Poly v(n),a(n+2);
        Z fac;
        for(int k=0;k<nr*(height+1);k++){
            bool nz=false;
            for(int j=0;j<n+2;j++){
                a[j]=vals[j][k];
                nz|=a[j].nz();
            }
            if(!nz)continue;
            fac.set(1);
            for(int j=0;j<n+2;j++){
                if(j>1)mpz_mul_ui(fac.x,fac.x,j);
                if(j>=n&&a[j].nz())throw 9;
                if(!mpz_divisible_p(a[j].x,fac.x))throw 10;
                for(int t=n+1;t>j;t--)mpz_sub(a[t].x,a[t].x,a[t-1].x);
                mpz_divexact(a[j].x,a[j].x,fac.x);
            }
            for(auto&t:v)t.set(0);
            for(int i=n-1;i>=0;i--){
                for(int j=n-i-1;j>=0;j--){
                    mpz_mul_si(v[j].x,v[j].x,-lo-i);
                    if(j)mpz_add(v[j].x,v[j].x,v[j-1].x);
                    else mpz_add(v[j].x,v[j].x,a[i].x);
                }
            }
            out<<tag<<' '<<k/(height+1)<<' '<<k%(height+1);
            int m=n;while(m&&!v[m-1].nz())m--;
            for(int j=0;j<m;j++){
                auto&x=v[j];
                string s(mpz_sizeinbase(x.x,10)+3,'\0');
                mpz_get_str(&s[0],10,x.x);out<<' '<<s.c_str();
            }
            out<<'\n';
        }
    }
};
int main(int argc,char**argv){
    if(argc<3)return 1;
    auto start=clock();
    auto elapsed=[&](){return double(clock()-start)/CLOCKS_PER_SEC;};
    try{
        ifstream in(argv[1]);if(!in)return 2;
        Dag d;d.read(in);
        cout<<"DAG read in "<<elapsed()<<" s, "<<d.nbuf<<" buffers"<<endl;
        ofstream out(argv[2]);if(!out)return 3;
        bool probe=argc>3;
        for(int t=0;t<d.nt;t++){
            d.solve(t,out,probe);
            cout<<"column "<<t+1<<'/'<<d.nt<<", "<<elapsed()<<" s"<<endl;
            if(probe)return 0;
        }
        if(!out)return 4;
        cout<<"Exact degree checked at two additional integer nodes."<<endl;
    }catch(int code){
        cerr<<"DAG failed check "<<code<<endl;
        return 10+code;
    }
    return 0;
}

