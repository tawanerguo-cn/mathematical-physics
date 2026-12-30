using Out=std::array<std::array<long double,5>,5>;
inline S exp4(T x){const T h=x*x/2;return {1,x,h,h*x/3,h*h/6};}
S axis(const Node4&p,int rate,bool pole){
    if(std::abs(rate)>mxrate||(pole&&rate<=0))throw std::runtime_error("bad rate");
    S q=pole?p.pole[rate]:p.reg[std::abs(rate)];
    T f=pole?2:1;
    for(int i=0;i<5;i++){q[i]*=f;f*=rate<0?T(-.5):T(.5);}
    return q;
}
using Form=std::array<int,6>;
struct ChartTerm{
    Form coef;
    int rate[4];bool mask[4];
    int shift;
    ChartTerm()=default;
    ChartTerm(const Chart4&c,const Form&f,const int*o,bool isF):coef(f),shift(2){
        for(int k=0;k<4;k++){
            int a=0;
            for(int j=0;j<6;j++)a+=f[j]*c.edge[j][k];
            rate[k]=a;
            mask[k]=c.pole[k]&&c.edge[o[0]][k]==0&&(!isF||c.edge[o[1]][k]+c.edge[o[2]][k]+c.edge[o[3]][k]+c.edge[o[4]][k]>0);
            if(mask[k])shift--;
            if(mask[k]&&a<=0)throw std::runtime_error("zero rate");
        }
    }
};
struct NodeTerm{
    T shift=0;
    S basis={1,0,0,0,0};
    int low=0;
    bool active=true;
    void init(const ChartTerm&c,const Node4*t[4],const bool end[4]){
        low=c.shift;
        for(int l=0;l<4;l++){
            bool u=c.mask[l];int r=c.rate[l];
            if(!u&&end[l]){active=false;return;}
            if(!u)for(auto&v:basis)v/=t[l]->x;
            shift+=r*t[l]->logt/2;
            basis=mul(basis,axis(*t[l],r,u));
        }
    }
    void eval(T logw,T val,std::array<long double,5>&out)const{
        if(!active)return;
        S a=mul(basis,exp4(logw-shift));
        for(int l=low;l<5;l++)out[l]+=val*a[l-low];
    }
};
struct C4 {
    ChartTerm fields[6];
    void init(const Chart4&c,const int*o){
        for(int j=0;j<4;j++){
            bool gf=j<2;
            Form f{};
            f[o[0]]=(gf?-4:-2)+2*(j&1);
            f[o[5]]=gf?0:2;
            for(int k=1;k<=4;k++)f[o[k]]=gf?2:1;
            fields[j]=ChartTerm(c,f,o,gf);
        }
        for(int a=0;a<2;a++){
            Form g=fields[0].coef;g[o[0]]-=2;g[o[1+a]]+=2;g[o[3+a]]+=2;
            fields[4+a]=ChartTerm(c,g,o,true);
        }
    }
};
void block(const Chart4&C,int small,const std::vector<Node4>&N,Out&out){
    const int n=N.size()-1;const bool *pole=C.pole;
    C4 cfg[6];for(int l=0;l<6;l++)cfg[l].init(C,ord[l]);
    for(int i=0;i<n+pole[0];i++)
    for(int j=0;j<n+pole[1];j++)
    for(int k=0;k<n+pole[2];k++)
    for(int l=0;l<n+pole[3];l++){
        const Node4* t[]={&N[i],&N[j],&N[k],&N[l]};
        const bool end[]={i==n,j==n,k==n,l==n};
        T scale[4]={1,1,1,1},det=1;
        for(int u=0;u<4;u++){
            for(int v=0;v<4;v++)if(C.mat[u][v])scale[u]*=t[v]->x;
            det*=t[u]->jac;
        }
        T a=scale[0],b=scale[1],c=scale[2],q=scale[3];
        T r[]={1,a,a*b,a*b*c};
        T P=r[1]*r[2]*r[3],L=pi-std::acos(q/2);
        NodeTerm cells[6][6];
        for(int h=0;h<6;h++)for(int w=0;w<6;w++)cells[h][w].init(cfg[h].fields[w],t,end);
        for(int m=0;m<n;m++){
            const Node4& az=N[m];
            T ct=-std::cos(L*az.x);
            T rho=std::sqrt(1+q*q-2*q*ct);
            T wt=8*L*sq(P*q)*det*az.jac*az.reg[0][0]/pi;
            for(int flip=0;flip<2;flip++){
                int large=(small+1+flip)%3;
                T s[3]={1,1,1},e[6]={},M=0,E[4]={};
                s[small]=q;s[large]=rho;
                for(int h=0;h<6;h++){
                    e[h]=r[first[h]]*r[second[h]]*s[pair4[h]];
                    M+=e[h];E[first[h]]+=e[h];E[second[h]]+=e[h];
                }
                auto diff=[&](int h,int k){
                    T f;
                    if(h==large&&k!=small)f=q*(q-2*ct);
                    else if(k==large&&h!=small)f=-q*(q-2*ct);
                    else f=sq(s[h])-sq(s[k]);
                    return f*P/(M*M);
                };
                T Z[]={diff(1,2),diff(0,2),diff(0,1)};
                T obs=0,logs[6];
                for(int h=0;h<6;h++){
                    T y=e[h]*M/(E[first[h]]*E[second[h]]);
                    obs+=3*(e[h]/M)*(1-y);e[h]/=M;logs[h]=std::log(e[h]);
                }
                const T w=wt*obs/sq(M*M);
                for(int h=0;h<6;h++){
                    auto o=ord[h];
                    S f{},g{};
                    gg(e[o[0]],e[o[1]],e[o[2]],e[o[3]],e[o[4]],e[o[5]],Z[h/2],f.data(),g.data());
                    const T lf=logs[o[1]]+logs[o[2]]+logs[o[3]]+logs[o[4]]-2*logs[o[0]];
                    const T la=lf/2+logs[o[5]];
                    cells[h][0].eval(lf,w*f[0],out[0]);
                    cells[h][1].eval(lf+logs[o[0]],w*f[0],out[1]);
                    cells[h][2].eval(la,w*g[0],out[2]);
                    cells[h][3].eval(la+logs[o[0]],w*g[0],out[3]);
                    for(int a=0;a<2;a++)cells[h][4+a].eval(lf+logs[o[1+a]]+logs[o[3+a]]-logs[o[0]],w*f[0]/2,out[4]);
                }
            }
        }
    }
}
int main(int argc,char**argv){
    int n=std::atoi(argv[1]),mapping=std::atoi(argv[2]);
    tiny=std::strtod(argv[3],nullptr);legacy26=std::atoi(argv[4])==26;
    Out out{};
    auto nodes=grid4(n,mapping);
    for(int s=0;s<3;s++)for(int c=0;c<(s==0?(legacy26?3:6):5);c++)block(make4(s,c),s,nodes,out);
    for(auto &q:out){
        for(auto x:q)std::cout<<std::setprecision(18)<<x<<' ';
        std::cout<<'\n';
    }
}
