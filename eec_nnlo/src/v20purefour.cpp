// Open-angle, four-dimensional two-gluon tree with analytic recoil weights.
// The generated header extracts grid4, image4 and G_F at epsilon=0.
#include "v20purefour_base.hpp"
using Vec=std::array<long double,5>;
using Out=std::array<std::array<Vec,3>,2>;
bool legacy_ratio=false;
bool rescale_az=false;

Image detector_image(int sector,T X,T Y,T b,T r){
    if(!legacy_ratio)return image4(sector,X,Y,b,r);
    // Independent energy variable y/x, with its own non-rational Jacobian.
    Geometry p=geometry(sector,X,Y,b,r);
    return {p.g,p.a,p.b,p.u,p.h,p.v,p.k,p.m,p.P,p.Q,p.L,p.w,0};
}

struct Shift {
    int x,y,p,skip;
    bool dx,dy,px,py;
    Shift(int sector,int chart,int rev,int pos,int k){
        const bool ext=sector==5;
        const int qa=ord[pos][0],gg=ord[pos][5];
        const int coll=sector>=4?5:(rev?3:1);
        // Only a soft gluon or a quark-gluon coincidence has a residue.
        int a=ext?0:((qa==1||qa==3||qa==5)?2*k:4);
        int b=coll==qa?2*k-4:(coll==gg?0:2);
        int c=(qa==0||qa==3||qa==4)?k:2;
        dx=!ext&&chart==2;dy=chart>0;
        px=dx&&a==4;py=dy&&b==2;
        skip=2-int(px)-int(py);
        if(chart==0){x=ext?0:a+2*c;y=b+2*c;p=c;}
        else if(chart==1){x=a+2*c;y=b;p=b+2*c;}
        else{x=a;y=b;p=(ext?b:a)+2*c;}
        if(std::max({abs(x),abs(y),abs(p)})>mxrate)std::abort();
    }
};

inline S weight(const Node4& t,int a,bool pole){
    if(pole)return t.pole[a];
    S r=t.reg[abs(a)];
    if(a<0){r[1]=-r[1];r[3]=-r[3];}
    return r;
}
inline S exp4(T x){
    const T h=x*x/2;
    return {1,x,h,h*x/3,h*h/6};
}

void block(int sector,int chart,const std::vector<Node4>& grid,
           const std::vector<Node4>& az,Out& out){
    const bool ext=sector==5;
    const int n=int(grid.size())-1;
    const int xend=n+int(!ext&&chart==2),yend=n+int(chart>0);
    T ratio=1;
    if(rescale_az && (sector==2||sector==3)){
        const T c=std::sqrt((eta-t0)/(2*t0));
        ratio=std::min(T(1),sector==2?c:1/c);
    }
    struct Cell { int row,rev,pos,shift; T sub[2]; S W[2],U[2]; };
    for(int ki=0;ki<n;ki++)for(int xi=0;xi<xend;xi++)for(int yi=0;yi<yend;yi++){
        const auto& K=grid[ki];const auto& u=grid[xi];const auto& v=grid[yi];
        T X=u.x,Y=v.x,t=K.x,r,det;
        if(ext){
            if(chart==0){r=Y*Y*t;det=Y/X;}
            else{r=t*t;Y*=t;det=2*t/X;}
        }else if(chart==0){r=sq(X*Y)*t;det=X*Y;}
        else if(chart==1){r=sq(X*t);Y*=t;det=2*X*t;}
        else {r=t*t;X*=t;det=2*t;}
        T jac=det*K.jac*u.jac*v.jac;
        Cell C[12]={};int count=0;
        for(int rev=0;rev<2;rev++)for(int pos=0;pos<6;pos++){
            Shift h[2]={Shift(sector,chart,rev,pos,0),Shift(sector,chart,rev,pos,1)};
            if((xi==n&&!h[0].px)||(yi==n&&!h[0].py))continue;
            T fac=jac;
            if(h[0].dx&&!h[0].px)fac/=u.x;
            if(h[0].dy&&!h[0].py)fac/=v.x;
            auto &a=C[count++];
            a.row=pos==0?0:(pos==1?2:1);a.rev=rev;a.pos=pos;a.shift=h[0].skip;
            for(int k=0;k<2;k++){
                const auto& d=h[k];
                a.W[k]=mul(mul(weight(u,d.x,d.px),weight(v,d.y,d.py)),weight(K,d.p,false));
                for(T& w:a.W[k])w*=fac;
                a.sub[k]=d.x*u.logt+d.y*v.logt+d.p*K.logt;
            }
        }
        for(int bi=0;bi<n;bi++){
            auto &B=az[bi];
            T scale=1+(ratio-1)*B.x;
            auto I=detector_image(sector,X,Y,ratio*B.x/scale,r);
            const T E[2][6]={{I.g,I.A*I.u,I.A*I.h,I.B*I.v,I.B*I.k,I.m},
                             {I.g,I.A*I.v,I.A*I.k,I.B*I.u,I.B*I.h,I.m}};
            T LOG[2][6];T SUM[2]={};
            for(int j=0;j<2;j++)for(int i=0;i<6;i++){
                LOG[j][i]=std::log(E[j][i]);SUM[j]+=LOG[j][i];
            }
            const T fac=I.w*B.jac*B.reg[0][0]*ratio/(scale*scale);
            for(int l=0;l<count;l++){
                auto& a=C[l];const auto o=ord[a.pos];const T *e=E[a.rev];
                const T amp=pure_gf(e[o[0]],e[o[1]],e[o[2]],e[o[3]],e[o[4]],e[o[5]])*fac;
                const T qa=LOG[a.rev][o[0]],h=SUM[a.rev]-3*qa-LOG[a.rev][o[5]];
                for(int k=0;k<2;k++){
                    const S M=exp4(h+k*qa-a.sub[k]);
                    for(int j=0;j<5;j++)a.U[k][j]+=amp*M[j];
                }
            }
        }
        for(int l=0;l<count;l++){
            const auto& a=C[l];
            for(int k=0;k<2;k++){
                S M=mul(a.U[k],a.W[k]);
                for(int j=a.shift;j<5;j++)out[k][a.row][j]+=M[j-a.shift];
            }
        }
    }
}
int main(int argc,char**argv){
    if(argc>=2&&std::string(argv[1])=="moments"){
        const int n=12;
        auto g=grid4(n,1);long double worst=0;
        for(int rate=-4;rate<=8;rate++)for(int pole=0;pole<=1;pole++){
            if(pole&&rate!=2&&rate!=4)continue;
            for(int j=0;j<n+pole;j++)for(int k=0;k<5;k++){
                long double got=0;
                for(int h=0;h<n+pole;h++){
                    auto W=weight(g[h],rate,pole);
                    got+=W[k]*(h==n?int(j==0):powl(g[h].x,j));
                }
                long double expect=(!pole?powl(-rate,k)/powl(j+1,k+1):
                                  j==0?(k==0?1.L/rate:0):k==0?0:powl(-rate,k-1)/powl(j,k));
                worst=std::max(worst,fabsl(got-expect)/(1+fabsl(expect)));
            }
        }
        std::cout<<std::setprecision(18)<<worst<<'\n';
        return 0;
    }
    if(argc>=2&&std::string(argv[1])=="local"){
        T a,b,c,d,e,f;
        while(std::cin>>a>>b>>c>>d>>e>>f)
            std::cout<<std::setprecision(19)<<pure_gf(a,b,c,d,e,f)<<"\n";
        return 0;
    }
    if(argc<3)return 2;
    z=std::strtold(argv[1],nullptr);int n=std::atoi(argv[2]);
    int m=argc>3?std::atoi(argv[3]):2,az=argc>4?std::atoi(argv[4]):1;
    if(argc>5)tiny=std::strtold(argv[5],nullptr);
    legacy_ratio=argc>6&&std::atoi(argv[6])!=0;
    rescale_az=az==-1;
    if(rescale_az)az=1;
    if(!(z>0&&z<1&&m>0&&n>=2&&az>0&&tiny>0))return 2;
    t0=std::sqrt(z)/(1+std::sqrt(1-z));eta=(1+t0)/2;
    auto U=grid4(n,m),B=grid4(n,az);
    Out out{};
    for(int i=0;i<6;i++)for(int j=0;j<3;j++)
        if(i!=5||j!=1)block(i,j,U,B,out);
    for(auto &a:out)for(auto& row:a){
        for(auto v:row)std::cout<<std::setprecision(19)<<v<<" ";
        std::cout<<"\n";
    }
}
