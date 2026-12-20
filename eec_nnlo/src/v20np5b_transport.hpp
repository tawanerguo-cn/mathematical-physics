// Change of the two radial lower cutoffs under an exact reference-triangle
// partition. Inputs are already evaluated on one of the two simple faces.
struct Logs {R original=0,same=0;};
static Logs pair_log(int p,int daughter,const ::E&e,const rr::M&D,R inv_scale,
                     int i,int j,int m,int mode){
    int b[3],n=0;
    for(int k=0;k<5;k++)if(k!=p&&k!=daughter)b[n++]=k;
    R val[3],lg[3],F[3],sum=0,lo=1.e300L;
    for(int k=0;k<3;k++){
        int a=b[(k+1)%3],h=b[(k+2)%3];
        val[k]=D[a][h]/(D[p][a]*D[p][h]);
        lo=min(lo,val[k]);lg[k]=log(val[k]*inv_scale);sum+=lg[k];
    }
    R L=0,C=0;
    for(int k=0;k<3;k++)L+=rr::gate(val[k]/lo);
    for(int k=0;k<3;k++){
        R w=rr::gate(val[k]/lo)/L;
        F[k]=(1-w)*lg[k]+w*(sum-lg[k])/2;
        C+=w*(sum-lg[k])/2;
    }
    auto pi=[&](int a,int b,int c){return sq(e[a]*e[b]*e[c])*D[a][b]*D[b][c]*D[c][a];};
    R r[7],l[7];r[0]=pi(b[0],b[1],b[2]);l[0]=C;
    for(int k=0;k<3;k++){
        int a=b[(k+1)%3],h=b[(k+2)%3];
        for(int c=0;c<2;c++){
            r[2*k+1+c]=pi(c?daughter:p,a,h);
            l[2*k+1+c]=F[k];
        }
    }
    R high=*max_element(r,r+7),old=0,norm=0;
    for(int k=0;k<7;k++){R w=rr::gate(high/r[k]);old+=w*l[k];norm+=w;}
    R same=0,den=0;
    for(int k=0;k<5;k++)if(k!=i&&k!=j&&(m>>k&1)){
        R A=0;
        for(int h=0;h<5;h++)if(m>>h&1)A+=e[h]*D[k][h];
        R w=mode==4?e[k]*sqrt(D[i][k]*D[j][k]):e[k]*D[i][k]*D[j][k]/A;
        if(!w)continue;
        int tri=(1<<i)|(1<<j)|(1<<k);
        R score=C;
        for(int a=0;a<3;a++)if(!(tri>>b[a]&1))score=F[a];
        same+=w*score;den+=w;
    }
    return {old/norm,same/den};
}
static Logs triple_log(int chart,const ::E&e,R u,R cd,int i,int j,int m,int mode){
    int I[3]={0,3,4};
    R x=chart==1?u:1+u+2*sqrt(u)*cd,y=chart==1?1+u-2*sqrt(u)*cd:u;
    R d[3][3]={{0,1,x},{1,0,y},{x,y,0}};
    R high=max({sq(e[0]),sq(e[3]),sq(e[4])}),old=0,norm=0,same=0,den=0;
    for(int h=0;h<3;h++){
        int a=(h+1)%3,b=(h+2)%3;
        R U=d[h][a],V=d[h][b],T=d[a][b],C=rr::gate(8*T/min(U,V));
        R X=rr::gate(V/U),Y=rr::gate(U/V);
        R q=(1-C)*X/(X+Y)+C/2;
        R L=q*log(U)+(1-q)*log(V);
        R w=rr::gate(high/sq(e[I[h]]));old+=w*L;norm+=w;
        R weight=i&&j?(m>>I[h]&1?e[I[h]]:0):(h==0?1:0);
        same+=weight*L;den+=weight;
    }
    return {old/norm,same/den};
}
