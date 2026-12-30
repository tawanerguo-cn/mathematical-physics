// Unbinned C-parameter measurement. Reuse the unsymmetrized crossed trace.
#include "v20ident.cpp"
namespace cmex {
using namespace exchange5;
R measure(const Event& p,const M& m,int n) {
    R y=0;
    for(int i=0;i<n;i++)for(int j=0;j<i;j++)
        y+=m[i][j]*(p[i].n()+p[j].n()).norm2();
    return y*R(.75);
}
R jac4(const M&s,R H,int mode){
    R v=s[1][2]+s[2][3]+s[1][3],q=s[0][1]+s[0][2]+s[0][3];
    R J=2*pi*sqrt(v/H)*q*sqrt(s[1][2]*s[2][3])/(H*H);
    if(mode&2048)J*=2*sqrt(sqrt(v/H));
    if(mode&4096)J*=pi*sqrt(s[1][3]*(s[1][2]+s[2][3]))/v;
    if(mode&8192){
        R L=s[0][1]*v/(q*(s[1][2]+s[1][3]));
        J*=pi*sqrt(L*(1-L));
    }
    return J;
}
Row counter(const Event& p,const M&s,int i,int j,int mode,R& invjac){
    R m=s[i][4]+s[j][4]+s[i][j];
    R x=s[i][4]/m,y=s[j][4]/m,r=s[i][j]/m;
    Event a=p;
    a[j]=p[j]*(m/(s[j][4]+s[i][j]));
    a[i]=p[i]+p[4]+p[j]-a[j];
    M S=inv(a,4);
    R jac=(mode&1024)?pi*sqrt((x+y)*r):2*sqrt(x+y);
    invjac+=1/(jac4(S,1,mode)*m*jac*pi*sqrt(x*y));
    if(mode&2)if(min(x,y)>=((mode&16)?.005L:.035L))return {};
    R g=(2*r+x*x+y*y)/(m*x*y);
    R value=measure(a,S,4)*g*e4(S);
    return (std::abs(i-j)==2?Row{-1,-.5}:Row{1,.25})*value;
}
void orient(int& i,int& j,int mode){
    if(mode&8)if(j==0||i==2)std::swap(i,j);
}
Event branch(const double*x,int mode,int ch,R u){
    R y[8];for(int k=0;k<8;k++)y[k]=R(x[k]);
    R jac;
    if(mode&2048)y[1]=sq(y[1]);
    if(mode&4096)y[2]=sq(sin(pi*y[2]/2));
    if(mode&8192)y[4]=sq(sin(pi*y[4]/2));
    R lambda=(mode&1024)?sq(sin(pi*u/2)):u*u;
    if(ch<0){
        y[0]=1-lambda;
        if(mode&16384){
            int a=int(y[6]*4);
            y[6]=(a+sq(4*y[6]-a))/4;
        }
        return generate(y,jac);
    }
    y[0]=1;
    Event p=generate(y,jac);
    int i=1;
    while(ch>=i){ch-=i;i++;}
    int j=ch;
    orient(i,j,mode);
    R X=lambda*sq(sin(pi*y[6]/2)),Y=lambda*sq(cos(pi*y[6]/2)),r=1-lambda;
    Vec a=p[i].n(),b=p[j].n();
    Vec l=a.cross(b).unit(),v=a.cross(l);
    R time=2*(v*b)/(a-b).norm2();
    Q h{time,a*time+v},h2{0,l};
    Q k=(h*cos(2*pi*y[7])+h2*sin(2*pi*y[7]))*(sqrt(edge(p[i],p[j])*X*Y*r)/(1-X));
    p[4]=(p[i]*Y+p[j]*(X*r))*(1/(1-X))+k;
    p[i]=(p[i]*r+p[j]*(X*Y))*(1/(1-X))-k;
    p[j]=p[j]*(1-X);
    return p;
}
void one(const double*x,int mode,double*&out,R mix,R z=-1,R zjac=1){
    R jac=1;
    int ch=-1;
    R u=R(x[0]);
    if(mix>=0){
        if(u<mix)u/=mix;
        else{
            u=(u-mix)*6/(1-mix);
            ch=int(u);u-=ch;
        }
    }
    Event p=mix<0?generate(x,jac):branch(x,mode,ch,u);
    M s=inv(p,5);
    R a=s[0][1]+s[0][2]+s[0][3];
    R v=s[1][2]+s[2][3]+s[1][3],H=a+v,w=v/H;
    R A=H*s[0][4]/a,B=0;
    for(int k=1;k<4;k++)B+=s[k][4];
    B-=w*A;
    R energy=s[0][4]+s[1][4]+s[2][4]+s[3][4];
    R T=6*H*(2*H+A*A+B*B)/((A+B)*(A+H)*(B+H));
    R P=split(s[0][1]/a,s[0][2]/a,s[0][3]/a,s[1][2],s[1][3],s[2][3]);
    R t=T*P;
    if(mode&4)if(w>((mode&32)?.01L:.0625L))t=0;
    Row r=z<0?real5(s)*measure(p,s,5):Row{};
    Row c{};
    R invjac=0,base=0;
    R norm=exchange5::abs(r.f)+exchange5::abs(r.g)+exchange5::abs(t);
    for(int i=0;i<4;i++)for(int j=0;j<i;j++){
        int l=i,h=j;orient(l,h,mode);
        Row v=counter(p,s,l,h,mode,invjac);
        norm+=exchange5::abs(v.f)+exchange5::abs(v.g);
        c=c+v;
    }
    if(mix>=0){
        for(int i=0;i<4;i++){
            R h=0;
            for(int j=0;j<4;j++)h+=s[i][j];
            R a0=sqrt(energy*h/(H*s[i][4]));
            base+=(mode&16384)?a0*sqrt(a0)/4:a0/2;
        }
        R volume=(mode&1024)?pi*sqrt(energy*H):2*sqrt(energy);
        base/=4*volume*energy*H*H*jac4(s,H,mode);
        jac=1/(mix*base+(1-mix)*invjac/6);
    }
    if(z>0){
        Triple tr=event(p,z,mode);
        R factor=6*z*(1-z)*zjac;
        r=tr.r*factor;c=tr.c*factor;t=tr.t.f*factor;
        norm=exchange5::abs(r.f)+exchange5::abs(r.g)+exchange5::abs(c.f)+exchange5::abs(c.g)+exchange5::abs(t);
    }
    Row q=r-c-Row{t,0};
    for(R a0:{q.f,q.g,norm,r.f,r.g,c.f,c.g,t,R(1),measure(p,s,5)})*out++=double(jac*a0);
}
}
API void cmex_eval(int n,const double*x,int mode,double mix,double*out){
    for(int i=0;i<n;i++)cmex::one(x+8*i,mode,out,mix);
}
API void cmex_angle(int n,const double*x,int mode,double mix,double*out){
    for(int i=0;i<n;i++,x+=9){
        R a=pi*x[8]/2;
        cmex::one(x,mode,out,mix,sq(exchange5::sin(a)),pi*exchange5::sin(a)*exchange5::cos(a));
    }
}
API void cmex_four(int n,const double*x,double*out){
    for(int i=0;i<n;i++,x+=8){
        R y[8];for(int j=0;j<8;j++)y[j]=x[j];
        y[0]=1;
        R unused;
        Event p=generate(y,unused);
        M s=inv(p,4);
        R J=cmex::jac4(s,1,0);
        R base=J*cmex::measure(p,s,4)*e4(s);
        R same=s[0][2]*s[1][3],pair=s[1][2]*s[2][3];
        R all=same*pair*s[0][1]*s[0][3];
        for(R v:{J,base,base*R(log(double(pair))),base*R(log(double(all))),base*R(log(double(same)))})*out++=double(v);
    }
}

namespace cmex {
inline R lg(R x){
#ifdef CMQUAD
    return logq(x);
#else
    return std::log(x);
#endif
}
inline R pr(const Q& p,const Vec& n) {return p.e*(p.n()-n).norm2()/2;}

// Current hard frame. dOmega/(4 pi); near each emitter use the square
// root of the half angle as a radial integration coordinate.
Row soft_shift(const double*x,R z,int mode){
    R y[8];for(int h=0;h<8;h++)y[h]=x[h];
    y[0]=1;
    R temp;
    Event p=generate(y,temp);
    M s=inv(p,4);
    R phase=jac4(s,1,0);
    int m=int(4*y[6]);
    R a=4*y[6]-m;
    Vec n=rotor(p[m].n(),1-2*a*a,2*a*exchange5::sqrt(1-a*a),2*pi*y[7]);
    R weight=0;
    for(int h=0;h<4;h++)weight+=1/exchange5::sqrt((p[h].n()-n).norm2());
    Row out{};
    for(int k=0;k<4;k++)for(int l=0;l<k;l++){
        Flow F(p,4,k,l,z,mode);
        if(!F.wt)continue;
        Vec v=F.map(n);
        R d=exchange5::sqrt(v.norm2());
        Vec g=v*(1/d);
        R norm=0;
        for(int h=0;h<4;h++)norm+=exchange5::sqrt(F.map(p[h].v).norm2());
        M t=inv(F.hard,4);
        Row sum{};
        for(int i=0;i<4;i++)for(int j=0;j<i;j++){
            R U=pr(p[i],n)+pr(p[j],n);
            R I=pr(F.hard[i],g),J=pr(F.hard[j],g);
            R q=d*(I+J)*s[i][j]/(norm*U*t[i][j]);
            R kernel=t[i][j]*lg(q)/(I*J*cube(d));
            sum=sum+(i-j==2?Row{-2,-1}:Row{2,.5})*kernel;
        }
        out=out+sum*(F.wt*e4(t));
    }
    return out*(4*phase/weight);
}

R triple_shift(const double*x,R z,int mode){
    R y[8];for(int h=0;h<8;h++)y[h]=x[h];
    R H=y[0],w=R(.25);
    y[1]=.5;y[6]=exchange5::sqrt(y[6])/4;
    R temp;
    Event p=generate(y,temp,1);
    M s=inv(p,5);
    Event a{p[0]*(1/(1-w)),Q{1,{}}-p[4]-p[0]*(1/(1-w)),p[4]};
    Vec n=a[1].n(),v[3];
    R frac[3];
    for(int j=1;j<4;j++){
        frac[j-1]=s[0][j]/((1-w)*H);
        Q u=p[j]-a[0]*(edge(p[j],a[1])/H);
        v[j-1]=(u.v-n*u.e)*(1/frac[j-1]);
    }
    R out=0;
    for(int i=0;i<3;i++)for(int j=0;j<i;j++){
        Flow F(a,3,i,j,z,mode);
        if(!F.wt)continue;
        R L[3];int u=0;
        for(int k=0;k<3;k++)for(int h=k+1;h<3;h++)
            L[u++]=frac[k]*frac[h]*F.tangent2(n,v[k]-v[h]);
        R P=split(frac[0],frac[1],frac[2],L[0],L[1],L[2]);
        M t=inv(F.hard,3);
        R b=t[0][2],c=t[1][2];
        R T=(2*t[0][1]+b*b+c*c)/(b*c);
        R q=sq(F.hard[1].e/a[1].e)*(L[0]+L[1]+L[2])/(w*t[0][1]);
        out+=F.wt*T*P*lg(q)/cube(F.map(n).norm2());
    }
    R phase=(1-H)*(1-y[2])*pi*exchange5::sin(pi*y[3])/2;
    return out*(phase*sq(H*w));
}
}
API void cmex_shift(int n,const double*x,double z,int mode,double*out){
    for(int i=0;i<n;i++,x+=(z<0?9:8)){
        R q=z,jac=1;
        if(z<0){
            R a=pi*x[8]/2;
            q=sq(exchange5::sin(a));jac=6*q*(1-q)*pi*exchange5::sin(a)*exchange5::cos(a);
        }
        Row u=cmex::soft_shift(x,q,mode);
        *out++=double(jac*u.f);*out++=double(jac*u.g);
        *out++=double(jac*cmex::triple_shift(x,q,mode));
    }
}
