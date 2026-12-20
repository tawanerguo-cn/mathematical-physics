namespace cmmix {
inline T correlated(T x,T a,T &jac,T mix=T(0.42)){
    // Mixture of a uniform variable and a uniform variable with its
    // odds rescaled by a/(1-a). Invert the sum of the two CDFs.
    const T A=(1-mix)*(1-2*a);
    const T B=(1-mix)*a+mix*(1-a)-x*(1-2*a);
    const T C=x*a;
    const T disc=sqrt(std::max(T(0),B*B+4*A*C));
    const T u=B>0?2*C/(disc+B):(disc-B)/(2*A);
    jac/=1-mix+mix*(a*(1-a))/sq(a+(1-2*a)*u);
    return u;
}
T combined(const Frame& f,const T*t,const T*tc,T l,T d,T tiny){
    const T over=P(t[4])*P(t[5]);
    long double s=0;
    for(int k=0;k<4;k++){
        T axis[4]={(k&1)?t[0]:tiny,(k&2)?t[1]:tiny,l,d};
        T om[4]={(k&1)?tc[0]:1,(k&2)?tc[1]:1,0,0};
        Pair a[2];
        f.eval(axis,om,a,nullptr,1+(k==3));
        T z=a[0].val-(k==3?over*a[1].val:0);
        s+=(k==0||k==3)?z:-z;
    }
    return T(s);
}
}
extern "C" void interior(int n,const double*x,double*out,const double*p,double tiny,int mode){
    using namespace cmmix;
    for(int i=0;i<n;i++,x+=8,out++){
        T t[6],tc[6],j=1;
        for(int k=0;k<6;k++){
            T a=x[k];
            if(k==1&&(mode&16))a=correlated(a,x[0],j);
            if(k==5&&(mode&32))a=correlated(a,x[4],j);
            if((mode&128)&&k>=4){
                const T l0=x[2],angle=(k==4?x[7]:1-x[7]);
                const T b0=std::min(T(.45),l0);
                a=correlated(a,b0,j,T(.1)+T(.4)*angle*angle);
            }
            const T b=1-a,q=p[k],h=p[k+6];
            T l=std::pow(a,q),r=(h==0)?1-l:std::pow(b,h);
            t[k]=l/(l+r);tc[k]=r/(l+r);
            j*=h==0?q/a:tc[k]*(q/a+h/b);
        }
        T theta=x[6];
        if(mode&64){
            j*=T(.34)+T(.66)*6*theta*(1-theta);
            theta*=T(.34)+T(.66)*theta*(3-2*theta);
        }
        T f=((mode&8)?pi:2*pi)*theta,v=pi*x[7];
        if(mode&2){j*=2*(1-x[7]);v=pi*x[7]*(2-x[7]);}
        if(mode&256){
            const T b=x[7];
            j*=T(.4)+T(.6)*6*b*(1-b);
            v=pi*b*(T(.4)+T(.6)*b*(3-2*b));
        }
        Frame frame(t[4],t[5],tc[4],tc[5],f,v);
        const T l=t[2],d=t[3],w=1+d,h=2*sqrt(d)*frame.psi.r;

        T m=l;
        const T dg=sq(1-d)+4*d*sq(frame.psi.i);
        const T one_cos=8*d*sq(frame.psi.i)/dg;
        if(mode&4){
            const T om=(w+h)/(w-h),scale=std::min(T(1),(mode&512)?sqrt(om):om);
            const T den=tc[2]+l*scale;
            m*=scale/den;j/=den;
        }
        auto val=[&](){
            const T real=combined(frame,t,tc,m,d,tiny);
            const T col=combined(frame,t,tc,m,tiny,tiny);
            const T soft=combined(frame,t,tc,tiny,tiny,tiny);
            return real-col+one_cos*soft;
        };
        T z=val();
        if(mode&8){
            frame.phi=-frame.phi;
            z=(z+val())/2;
        }
        *out=j*z;
    }
}
