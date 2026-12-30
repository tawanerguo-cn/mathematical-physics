// Single-pair and triple faces with the new reference triangle.
// The caller includes the new partition in measured. Only m containing 012
// is eligible. For the swapped A face a mask swap is also required.
static R pair_new(int p,const ::E&e,R t,R c,int m){
#if NP5_COLOR != 2
    auto row=b5ap::core(p,e,t,c,[&](const b5ap::Args&arg){
        int mask=31;
        if(arg.selector&1)mask-=16;
        if(arg.selector&2)mask-=1<<p;
        if(arg.l>=0&&arg.l!=p)mask-=1<<arg.l;
        return m==mask?measured:0.L;
    });
    return row[2*color];
#else
    using v20ap::Inv;
    R h=1+t-2*sqrt(t)*c;
    R w=rr::nearest(t,h,1,0);
    if(!w)return 0;
    Inv D={{{0,1,1,t},{1,0,1,h},{1,1,0,1},{t,h,1,0}}};
    R P=e[p]+e[4],x=e[p]/P,y=e[4]/P,X=x*y;
    R ex=exp(-rr::cut*y/x)*x/y,ey=exp(-rr::cut*x/y)*y/x;
    R pref=(p==3?3:6)*w*t*sq(e[0]*e[1]*e[2]*e[3]*e[4])*measured/(e[p]*e[4]);
    int sel=(!(m&16))+2*(!(m>>p&1));
    int l=sel==3?p:p!=3&&!(m&8)?3:-1;
    ::E E=e;E[p]=!sel?P:sel==1?e[p]:sel==2?e[4]:0;
    R H=0;
    Inv S{};
    for(int i=0;i<4;i++)for(int j=0;j<i;j++){
        S[i][j]=S[j][i]=D[i][j]*E[i]*E[j];
        if(i!=l&&j!=l)H+=S[i][j];
    }
    R wt=pref/(H*H*H),pg=1/X-2+X,ex0=sel==1?ex:ey;
    R out=0;
    if(l<0){
        static constexpr int perm[6][4]={{0,1,2,3},{2,3,0,1},{0,2,1,3},{1,3,0,2},{0,3,1,2},{1,2,0,3}};
        for(auto&u:perm){
            int i=u[0],j=u[1],k=u[2],l=u[3];
            if(p==i||p==j)continue;
            R a=S[i][j]/H,b=S[i][k]/H,c=S[i][l]/H,d=S[j][k]/H,e=S[j][l]/H,h=S[k][l]/H;
            R X[4]={},Y[4]={};
            v20ap::gg(a,b,c,d,e,h,b*e-c*d,X,Y);
            out+=Y[0];
        }
        return out*(sel?-ex0:pg)*wt*4/(6*H);
    }
    for(int g=0;g<3;g++){
        int a=(g+1)%3,b=(g+2)%3;
        R z=S[a][g],w=S[b][g],tree=(2*S[a][b]*H+z*z+w*w)/(3*z*w);
        for(int k=0;k<3;k++){
            int i=(k+1)%3,j=(k+2)%3;
            R A=0;
            if(sel==3){
                auto dip=[&](R energy){
                    R a=D[p][i]*E[i]*energy,b=D[p][j]*E[j]*energy;
                    return S[i][j]/(a*b)*exp(-rr::cut*(a+b)/S[i][j]);
                };
                A=-pg*dip(P)+ex*dip(e[p])+ey*dip(e[4]);
            }else{
                if(j==p)swap(i,j);
                R W=v20ap::dip(S,i,j,l);
                auto change=[&](R f){return i==p?v20ap::dip(S,i,j,l,f)-W:0;};
                if(sel)A=ex0*((g==p?W:0)+change(sel==1?y/x:x/y)/2);
                else{
                    R dx=change(x),dy=change(y);
                    if(g==p)A=-pg*(W+(dx+dy)/2);
                    else A=-(2/y+y-2/x-x)*(dy-dx)/4;
                }
            }
            out+=(k==g?-1:1)*tree*A;
        }
    }
    return out*wt;
#endif
}
static R separate(const ::E&e,int m){
    if(color==2)return 0;
    auto one=[&](int p){
        R x=e[p],y=e[p+3],X=x*y/sq(x+y);
        if(m>>(p+3)&1)return array<R,3>{x+y,1-1.5L*X,sq(1-X)};
        R q=-exp(-rr::cut*y/x);
        return array<R,3>{x,q,q};
    };
    auto a=one(0),b=one(1);
    V v=hard(a[0],b[0],e[2],m);
    return 4*(color==1?v[0]*a[2]*b[1]+v[1]*a[1]*b[2]:v[2]*a[1]*b[1]);
}
static R single_tri(R w,R W,R t,R q,R f,R g,R k){
    R x=t/(t+q),y=q/(t+q),A=2/y-2+y,B=2/x-2+x;
    R P=color==1?((-f+g+k)*A+(-g+f+k)*B):2*(f*A+g*B);
    return -w*W*x*y*P/6;
}
// Non-R triple rows, with arbitrary reference weight included in W.
static R tri_new(R U,R V,R T,R t,R q,R p,R w,R W,R u,int sel){
    if(sel==2){
        // removed h with energy p; a,d have energies t,q, and distance T.
        R X=t*q/sq(t+q);
        R f=exp(-rr::cut*p/t)/U,g=exp(-rr::cut*p/q)/V;
        R k=T/(U*V)*exp(-rr::cut*p*(U/q+V/t)/T);
        if(color!=2)return single_tri(w,W*u/T,t,q,f,g,k);
        return -W*w*u*sq(1-X)*(f+g+k)/(3*T);
    }
    R f=exp(-rr::cut*t/p),g=exp(-rr::cut*q/p);
    R J=(1/(U*T)+1/(V*T)-1/(U*V)),X=t*U/(t*U+q*V),Y=t/(t+q);
    R K=t*q/(T*(t*U+q*V)*(t+q)),Z=sq(t*q*(U-V)/(T*(t*U+q*V)*(t+q)));
    R L0=(1-(X+Y-2*X*Y)/2)*J+Z-2*K;
    auto corr=[&](R U,R V,R t,R q,R f,R g){
        return f/U*(U/(V*T)*exp(-rr::cut*q*(V/t+T/p)/U)+exp(-rr::cut*q/t)/T-g/V);
    };
    R Cor=corr(U,V,t,q,f,g)+corr(V,U,q,t,g,f);
    R M=f*g/(U*V),N=Cor-f*g*L0;
    return w*W*u*(color==2?4*M+2*N:color==1?2*N:4*M)/6;
}
static R angular(int j,const rr::M&D,R u){
    R t=D[0][3],x=D[1][3],y=D[0][4],h=D[1][4],d=D[3][4];
    R f=1+t+x,g=1+y+h;
    R a=min({t,x,1.L})/f,b=min({y,h,1.L})/g;
    R chain=rr::gate(16*d/(f*g*min(a,b)));
    R W=rr::nearest(t,x,1,0);
    if(j==2)W*=chain/2;
    else W*=(1-chain)*rr::nearest(y,h,1,j?0:1);
    if(j==1)W*=rr::gate(u)/(rr::gate(u)+rr::gate(1/u));
    return 60*W;
}
static R partition(const rr::M&D,const ::E&e,int i,int j,int k,int m,int mode){
    auto f=[&](int l){
        if(mode==4)return e[l]*sqrt(D[i][l]*D[j][l]);
        R U=0;
        for(int h=0;h<5;h++)if(m>>h&1)U+=e[h]*D[h][l];
        return e[l]*D[i][l]*D[j][l]/U;
    };
    R w=f(k),den=w;
    for(int l=3;l<5;l++)if(m>>l&1)den+=f(l);
    return w/den;
}
