// Exact detector-energy chart for interior points, before changing angular ratios.
// z < 0 composes the inverse Jacobian at the input angle with a smooth test.
inline rr::M metric(int j,R t,R u,R c,R d,R cd){
    rr::M D{};
    for(int i=0;i<5;i++)for(int k=0;k<i;k++)D[i][k]=D[k][i]=1;
    R a=1+t-2*sqrt(t)*c,v=j?t*u:u,l=2*sqrt(v)*d,m=2*sqrt(t*v)*cd;
    D[0][3]=D[3][0]=t;
    D[1][3]=D[3][1]=a;
    D[0][4]=D[4][0]=j==0?1+v+l:j==1?v:t+v+m;
    D[1][4]=D[4][1]=j==0?v:j==1?1+v-l:a+v+m-l;
    D[3][4]=D[4][3]=j==0?a+v+l-m:j==1?t+v-m:v;
    return D;
}
inline V unit(int j,const E&e,R t,R u,R c,R d,R cd,int ext){
    if(t==0&&u==0)return j?nested(j,e):flagA(e);
    if(u==0)return pairface(j==0?1:j==1?0:3,e,t,c);
    if(t==0){
        if(j){
            tc::Num poly(j-1,e[3]/e[0],e[4]/e[0],sqrt(u));
            return triple(j,e,sqrt(u),cd,poly);
        }
        E a=e;
        swap(a[0],a[1]);swap(a[3],a[4]);
        int mask=chosen;
        chosen=(mask&4)|((mask&9)<<1)|((mask&18)>>1);
        V y=pairface(1,a,u,-d);
        chosen=mask;
        return y;
    }
    rr::M S{};
    R w=rr::chart(j,e.data(),t,u,c,d,cd,S);
    V y{};
    if(w>0){
        R H=0;
        for(int i=0;i<5;i++)for(int k=0;k<i;k++)if(chosen>>i&chosen>>k&1)H+=S[i][k];
        rr::Row v{};
        if(!ext&&chosen==31)fast0::five0(S,v);
        else if(!ext&&__builtin_popcount(chosen)==4)fast0::four0(S,__builtin_ctz(31-chosen),v);
        else if(ext==2){
            rrq::M m{};
            for(int i=0;i<5;i++)for(int k=0;k<5;k++)m[i][k]=S[i][k];
            rrq::Row q{};
            rrq::jet(m,chosen,H,q,1);
            for(int i=0;i<5;i++)v[i*3]=q[i*3];
        }else rr::jet(S,chosen,H,v,1);
        R p=w*t*u*(j?t:1)*sq(e[0]*e[1]*e[2]*e[3]*e[4])*measured/(H*H*H);
        for(int i=0;i<5;i++)y[i]=p*v[i*3];
    }
    return y;
}
inline V density(int j,const E&e,R t,R u,R c,R d,R cd,R target,int orientation,int ext,int which){
    auto D=metric(j,t,u,c,d,cd);
    V sum{};
    int pair=0;
    for(int a=0;a<5;a++)for(int b=a+1;b<5;b++,pair++){
        if(which>=0&&which!=pair)continue;
        int i=(orientation&1)?b:a,k=(orientation&1)?a:b;
        R g=D[i][k];
        if(g<=0)continue;
        for(int M=1;M<=31;M++){
            if(!(M>>i&M>>k&1)||__builtin_popcount(M)<3)continue;
            R Y=0,Z=0,H=0;
            for(int l=0;l<5;l++)if(l!=i&&(M>>l&1)){
                Y+=D[i][l]*e[l];Z+=D[k][l]*e[l];
                for(int h=0;h<l;h++)if(h!=i&&(M>>h&1))H+=D[h][l]*e[h]*e[l];
            }
            R z=target;
            if(z<0)z=g*(H+e[i]*Y)/(Y*(Z+e[i]*g));
            if(!(z>0&&z<1))continue;
            R root=(z*Y*Z-g*H)/((1-z)*g*Y);
            if(!(root>0))continue;
            chosen=M;
            measured=e[k]*g/(2*(1-z)*z*z*Y);
            // Orientations 2 and 3 must be averaged. Their partition of unity
            // cancels the finite step at a soft solution of the delta equation.
            if(orientation>=2){
                R xi=g*root/(z*(Z+root*g)),xk=g*e[k]/(z*Y);
                measured*=2*xi/(xi+xk);
            }
            if(target<0)measured*=fast0::weight(z,0)*(1-z)*g*e[i]/(Z+g*e[i]);
            E q=e;q[i]=root;
            plusv(sum,unit(j,q,t,u,c,d,cd,ext));
        }
    }
    chosen=0;
    return sum;
}
API void bulkroot(int count,int j,double*in,double*dst,int rot,int orientation,int ext,double target,int which){
    chosen=0;moment=0;
    for(int a=0;a<count;a++,in+=9){
        E e{};
        for(int i=0;i<5;i++)e[i]=in[i];
        R t=in[5],u=in[6];
        Parts p{};
        for(int k=0;k<rot;k++)for(int l=0;l<rot;l++){
            R x=in[7]+k*rr::pi/2,y=in[8]+l*rr::pi/2;
            R c=cos(x),d=cos(j?x+y:y),cd=cos(j?y:x-y);
            for(int r=0;r<4;r++)plusv(p[r],density(j,e,r&2?0:t,r&1?0:u,c,d,cd,target,orientation,ext,which),1.L/(rot*rot));
        }
        for(auto&v:p)for(R x:v)*dst++=double(x);
        for(int i=0;i<5;i++)*dst++=double(p[0][i]-(u<1)*p[1][i]-(t<1)*p[2][i]+(t<1&&u<1)*p[3][i]);
    }
}
