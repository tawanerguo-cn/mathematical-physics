// Split b integral_0^1 x^q (1-(1-r)x)^(b-1) dx, q=0,1,2, into
// a C^3 coefficient and r^b times a polynomial, without poles at r=1.
Jet mult(const Jet&,const Jet&);
Jet scale(Jet,T);
Jet plus(Jet,const Jet&);
void triangleWeights(T r,const Jet&small,const Jet&large,Jet*w){
    T s=1-r;
    Jet A{1},B{-1},J{};
    Jet rb{1};T lr=std::log(r);
    for(int k=1;k<5;k++)rb[k]=rb[k-1]*lr/k;
    const Jet br{0,rb[0],rb[1],rb[2],rb[3]};
    T sp=1;
    for(int q=0;q<3;q++){
        if(s<.025){
            J={};
            Jet P{0,1};
            for(int i=0;i<16;i++){
                J=plus(J,scale(P,1./(q+i+1)));
                P=mult(P,{s,-s/(1+i)});
            }
        }else if(q==0){
            J=scale(plus(Jet{1},scale(rb,-1)),1/s);
        }else{
            Jet old=J;
            J={};
            for(int j=1;j<5;j++)J[j]=((q*old[j]-br[j])/s-J[j-1])/q;
        }
        if(q){
            sp*=s;
            for(int j=1;j<5;j++){
                A[j]-=A[j-1]/q;
                B[j]-=(B[j-1]+(j==1?sp:0))/q;
            }
        }
        T Q=1+(q+1)*r*(1+(q+2)*r/2*(1+(q+3)*r/3));
        T cut=sq(sq(r))*(1+(q?4*s:0)+(q==2?10*s*s:0));
        w[q]=plus(mult(large,plus(scale(A,Q),scale(J,cut))),mult(small,scale(B,Q)));
    }
}
struct Batch {
    int side=0,n=0;
    Wide e[10]{},w[3][5]{};
    WideResult totals{};
    void apply(){
        if(!n)return;
        for(int i=n;i<LANES;i++){
            for(int j=0;j<10;j++)e[j][i]=1;
            for(int h=0;h<3;h++)for(int j=0;j<5;j++)w[h][j][i]=0;
        }
        WideResult v{};
        if(side)kernel3(e,v);else kernel2(e,v);
        for(int h=0;h<(side?2:3);h++)
        for(int i=0;i<5;i++)for(int j=0;j<5;j++)for(int k=0;k<=j;k++)totals[i][j]+=v[6*h+i][k]*w[h][j-k];
        n=0;
    }
    void add(const T*values,const Jet&small,const Jet&large){
        Jet g[3];
        T r=side?values[6]:values[0]/values[6];
        triangleWeights(r,small,large,g);
        for(int j=0;j<10;j++)e[j][n]=values[j];
        for(int h=0;h<3;h++)for(int j=0;j<5;j++)w[h][j][n]=g[h][j];
        if(++n==LANES)apply();
    }
    void finish(BulkResult&result){
        apply();
        for(int i=0;i<6;i++)for(int j=0;j<5;j++)for(int k=0;k<LANES;k++)result[i][j]+=totals[i][j][k];
    }
};
