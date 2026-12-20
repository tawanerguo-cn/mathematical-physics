template<class T> struct Event{
    using Vec=V<T>;using C=Cx<T>;
    T x,a,X[4],S[4][4],L[4],F[4][4],G,W;
    Vec N[4];Form<T> s[16];
    T ang(int i,int j)const{return (N[i]-N[j]).sq()/4;}
    T part(int i,int j,int k,int l)const{
        T A=S[i][j],B=S[i][k],D=S[j][k],C=S[i][l],E=S[j][l],F=S[k][l];
        return ((A+B+E+F)*(A*F-B*E-C*D)-2*B*(A+D)*(F+C)+2*E*C*D)/(A*F*(B+C+F)*(A+B+D));
    }
    template<class U> void init(const U *p){
        x=p[16];a=1-x;
        for(int i=0;i<4;i++,p+=4){
            X[i]=2*p[0];N[i]=Vec{T(p[1]),T(p[2]),T(p[3])}.unit();
        }
        int ix=0;W=0;
        for(int i=0;i<4;i++){
            s[10+i]={X[i]*(1-x/2),N[i]*(-x*X[i]/2)};
            L[i]=-3*a*a*X[i]*X[i]/(x*s[10+i].a);
            for(int j=i+1;j<=4;j++){
                if(j<4){
                    T t=ang(i,j);
                    T v=S[i][j]=S[j][i]=X[i]*X[j]*t;
                    s[ix++]={a*v,{}};W+=3*v*(1-t);
                }else s[ix++]={x*X[i]/2,N[i]*(-x*X[i]/2)};
            }
        }
        for(int i=0;i<4;i++)for(int j=i+1;j<4;j++)F[i][j]=-3*a*a*S[i][j]*S[i][j]/(s[10+i].a*s[10+j].a);
        G=part(0,1,2,3)-part(1,0,2,3)-part(0,1,3,2)+part(1,0,3,2);
    }
    C obs(const C*l,int obs)const{
        C s(obs?0:6*a/x);
        for(int i=0;i<4;i++){
            if(!(obs&~(1<<i)))s=s+(obs?C(L[i]):C(L[i])/l[i]);
            for(int j=i+1;j<4;j++){
                if(obs&~((1<<i)|(1<<j)))continue;
                C q(F[i][j]);
                if(!(obs&(1<<i)))q=q/l[i];
                if(!(obs&(1<<j)))q=q/l[j];
                s=s+q;
            }
        }
        return s;
    }
    T ct(Vec* K)const{
        T sum=0;
        for(int i=0;i<2;i++)for(int j=2;j<4;j++){
            T t=ang(i,j);
            sum+=((i+j)&1?-1:1)*(K?4*t/(((*K)-N[i]).sq()*((*K)-N[j]).sq()/4):2*ln(t));
        }
        return -4*a*sum*G*W/(x*x);
    }
};
// FINISH
template<class T>void compute(const double*p,double*out,bool raw,bool chart){
    Event<T> ev{};
    if(chart){
        T g=p[0],t=p[1],c=p[2],d=p[3],h=p[4];
        T r=(1-g)*(1+g),a=r*t,b=r*(1-t);
        T k=g*rt((1+r)*(1+a-b)*(1-a+b))/2;
        T E=(1+(a-b)*r)/2,F=1-E;
        T u=a*rt((1-c)*(1+c))/2,v=b*rt((1-d)*(1+d))/2;
        T j=v*h,l=v*rt((1-h)*(1+h));
        T e[]={(E+k*c)/2,u,0,(k+E*c)/2,
               (E-k*c)/2,-u,0,(k-E*c)/2,
               (F+k*d)/2,j,l,-(k+F*d)/2,
               (F-k*d)/2,-j,-l,-(k-F*d)/2,T(p[16])};
        ev.init(e);
    }else ev.init(p);
    T w=ev.x*ev.a*ev.a/64;
    Projector<T> pr(G,ev,w);
    V<T> K{T(p[17]),T(p[18]),T(p[19])};
    if(raw)K=K.unit();
    T y=raw?pr.eval({K,{}},0).a:pr.project(true);
    T c=w*ev.ct(raw?&K:nullptr);
    out[0]=double(y-c);out[1]=double(pr.loss);out[2]=double(y);out[3]=double(c);
}
extern "C" void csphere(int n,const double*p,double*out,int mode,double tol){
    for(int j=0;j<n;j++,p+=20,out+=5){
        int level=mode&3;bool raw=mode&4,chart=mode&8;
        if(!level)compute<double>(p,out,raw,chart);
        if(level==1)compute<long double>(p,out,raw,chart);
        if(level==2||(tol>0&&!(out[1]<tol))){
            compute<quad>(p,out,raw,chart);level=2;
        }
        out[4]=level;
    }
}
}
