// Independent projection along the two rows, with both simultaneous and
// ordered limits of each triple-collinear corner retained.
#include "v20cmpure.cpp"
namespace cm {
template<class F> inline F P(F r){return 1+sq(1-r);}
template<class F> inline F pair(F ui,F uj,F y,F z,F cs,F ss){
    F x=1-y-z, l=1-z,m=1-y;
    const F t=ui/(ui+uj), w=uj/(ui+uj);
    const F g=x+sq(sqrt(z*t)-sqrt(y*w)*cs)+y*w*ss*ss;
    const F d=1+x*x+(t*(x*l+m*m*m)+w*(x*m+l*l*l))/g
                 - x*y*z*(t*t+w*w)/(g*g);
    return d-P(y/l)*P(z)-P(z/m)*P(y);
}
// Four-body limit with one photon erased. The two mixed helicities are
// evaluated by reversing the opposite helicity pair of the same current.
template<class F> inline F soft2(F A,F B,const F*u,const F*v,const F*c,const F*s,int i,int j){
    using Z=purespin::detail::C<F>;
    F a=sqrt(u[i]),b=sqrt(u[j]);
    Z h=Z(c[i],s[i])*sqrt(v[i]),k=Z(c[j],s[j])*sqrt(v[j]);
    Z zi=h*a,zj=k*b,z=zi+zj;
    Z p=k*a,q=h*b,t=p-q;
    const F D=t.sq(),H=A+B-A*B+D;
    const F ia=1/(A*(v[i]+v[j])+D),ib=1/(B*(u[i]+u[j])+D);
    const F Ei=A*v[i]+B*u[i]+D,Ej=A*v[j]+B*u[j]+D;
    Z wi=Z(a)-z.cc()*h,wj=Z(b)-z.cc()*k;
    Z gi=h-z*a,gj=k-z*b;
    const F C=3*(A*B*z.sq()+(A*v[i]*wi.sq()+B*u[i]*gi.sq())/Ei+
        (A*v[j]*wj.sq()+B*u[j]*gj.sq())/Ej+D*(wi*b+k.cc()*gi).sq()/(Ei*Ej))/H;
    auto mixed=[&](int l,int r,Z g,Z d,Z f){
        Z w=g.cc()*d;
        Z x=d*(Z(B+v[l])-f*(B*ia));
        Z y=(f*u[r]-w*A)*(B*ia)+(f*v[l]-w*B).cc()*(A*ib)-Z((A+u[r])*(B+v[l]));
        return (x*z-g*d).sq()+(y+x*z.cc()).sq()+2*H*x.sq();
    };
    const F N=A*A+B*B+mixed(i,j,zi,zj,p*t.cc())+mixed(j,i,zj,zi,-q*t.cc());
    return C*N/(2*H*H*H);
}
template<class F> inline F value(F A,F B,const F *u,const F *v,const F*c,const F*s,
                               F*debug=nullptr){
    Local<F> all(A,B,u,v,c,s);
    F raw=all.C*all.N/(all.D*all.D*all.D);
    F one=0,two=0;
    for(int k=0;k<3;k++){
        int i=(k+1)%3,j=3-i-k;
        F R=A+u[k],S=B+v[k];
        F G=soft2(R,S,u,v,c,s,i,j);
        one+=(P(u[k]/R)+P(v[k]/S)-2)*G/3;
        F X=A+u[i]+u[j],Y=B+v[i]+v[j];
        F x=u[i]/X,w=u[j]/X,y=v[i]/Y,z=v[j]/Y;
        F D=X+Y-X*Y;
        F L=(X*X+Y*Y)*(6*X*Y*u[k]*v[k])/(X*v[k]+Y*u[k])/(D*D*D);
        F cs=c[i]*c[j]+s[i]*s[j],ss=c[i]*s[j]-c[j]*s[i];
        F H=pair(u[i],u[j],y,z,cs,ss)+pair(v[i],v[j],x,w,cs,ss)
              +4-(P(y)-2)*(P(w)-2)-(P(z)-2)*(P(x)-2);
        two+=H*L/6;
    }
    if(debug){debug[0]=raw;debug[1]=one;debug[2]=two;}
    return raw-one-two;
}
template<class F> void points(int n,const double*x,double*out){
    for(int k=0;k<n;k++,x+=8,out+=4){
        F u[3],v[3],c[3],s[3],A=1,B=1,b[3];
        for(int i=0;i<3;i++){
            u[i]=x[i];v[i]=x[i+3];A-=u[i];B-=v[i];
            c[i]=std::cos(i?F(x[5+i]):F(0));s[i]=std::sin(i?F(x[5+i]):F(0));
        }
        out[3]=value(A,B,u,v,c,s,b);
        for(int i=0;i<3;i++)out[i]=b[i];
    }
}
API void check(int n,const double*x,double*out,int prec){
    if(prec)points<long double>(n,x,out);else points<double>(n,x,out);
}
template<class F> void draw(int count,const double*x,double*out,int mode,F p,F q){
    constexpr F pi=F(3.1415926535897932384626433832795L);
    for(int a=0;a<count;a++,x+=8,out+=6){
        F z[4],w=6;
        for(int j=0;j<4;j++){z[j]=std::pow(F(x[j]),p);w*=p/x[j];}
        if(mode&4)for(int j=0;j<2;j++){
            F t=2*x[j+2],r=t<1?t:2-t,u=r*(2-r);
            z[j+2]=z[j]*std::pow(u,p);
            if(t>1)std::swap(z[j],z[j+2]);
            w*=4*x[j+2]*(1-r)/u;
        }
        F U,V,A,B;
        if(mode&1){
            F t=2*x[4];const bool top=t>=1;
            if(top)t=2-t;
            F ratio=mode&8?F(1.1):q;
            F g=std::pow(t,q),h=std::pow(F(x[5]),ratio);
            F j=g/(1+h),l=j*h;
            if(top){A=j;B=l;U=1-A;V=1-B;}
            else {U=l;V=j;A=1-U;B=1-V;}
            w*=4*q*ratio*j*l/(t*x[5]*U*V);
        }else{
            F s=x[4]*pi/2,t=x[5]*pi/2;
            U=sq(std::sin(s));V=sq(std::sin(t));A=sq(std::cos(s));B=sq(std::cos(t));
            w*=pi*pi/(std::tan(s)*std::tan(t));
        }
        F u0=U/(1+z[0]+z[0]*z[1]),v0=V/(1+z[2]+z[2]*z[3]);
        F u[3]={u0,u0*z[0],u0*z[0]*z[1]},v[3];
        F a0=2*pi*x[6],a1=2*pi*x[7];
        if(mode&16){
            F y=sqrt(F(x[6]));a0=pi*x[6]*y/2;a1=pi*x[7];
            w*=F(1.5)*y;
        }
        F c[3]={1,std::cos(a0),std::cos(a1)};
        F s[3]={0,std::sin(a0),std::sin(a1)};
        for(int k=0;k<6;k++){
            const int* m=perm[k];
            v[m[0]]=v0;v[m[1]]=v0*z[2];v[m[2]]=v0*z[2]*z[3];
            F res=value(A,B,u,v,c,s);
            if(mode&2){
                for(int j=1;j<=3;j++){
                    int i=(j&1)?1:2;
                    c[i]=-c[i];s[i]=-s[i];
                    res+=value(A,B,u,v,c,s);
                }
                c[2]=-c[2];s[2]=-s[2];
                res/=4;
            }
            out[k]=double(w*res);
        }
    }
}
API void batch(int n,const double*x,double*out,int mode,double p,double q,int prec){
    if(prec)draw<long double>(n,x,out,mode,p,q);else draw<double>(n,x,out,mode,p,q);
}
}

