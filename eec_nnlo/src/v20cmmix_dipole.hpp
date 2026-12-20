struct Dipole{
    ChartTerm terms[2];
    Branch pv{1,1,1};
    bool minus;
    int M,N;
    Form f;
    void set(const Chart4&c,const int*o,int a,int b,int i,int m,int n,bool ab){
        int sign=0;
        auto test=[&](bool strong){
            for(int l=0;l<4;l++){
                bool ok=c.pole[l]&&c.edge[o[0]][l]==0&&c.edge[o[1]][l]+c.edge[o[2]][l]+c.edge[o[3]][l]+c.edge[o[4]][l]>0;
                if(ok!=strong)continue;
                int p=c.edge[m][l]-c.edge[n][l];
                if(!sign&&p)sign=p;
                if(strong&&p*sign<0)throw std::runtime_error("opposite rates");
            }
        };
        test(true);if(!sign)test(false);
        minus=ab;
        const bool swap=sign<0;
        M=swap?n:m;N=swap?m:n;
        pv=ab?Branch(.5,.5,1):(swap?Branch(1,.5,.5):Branch(.5,1,.5));
        f={};f[o[0]]=-4;f[o[1]]+=2;f[o[2]]+=2;f[o[3]]+=2;f[o[4]]+=2;
        f[a]--;f[b]--;
        f[i]+=int(4-2*pv.c);f[N]+=int(2*pv.c);
        terms[0]=ChartTerm(c,f,o,true);
        Form q=f;
        int r=int(2*(pv.b+pv.c));
        q[M]+=r;q[N]-=r;
        terms[1]=ChartTerm(c,q,o,true);
    }
    void eval(const T*l,const NodeTerm *w,T val,int num,std::array<long double,5>&out)const{
        if(!w[0].active)return;
        T x=l[M]-l[N],L=0;
        for(int k=0;k<6;k++)L+=f[k]*l[k];
        L/=2;
        T u=0,v=0,t=0;
        if(num>0){
            hpl(std::exp(-std::abs(x)),u,v,t);
            if(x>0){
                const T Z=1.6449340668482264365L,V=1.2020569031595942854L,P=1.0823232337111381915L;
                t+=sq(sq(x))/24-x*u-2*v-7*P/4+V*x;
                u-=x*(sq(x)/6+Z);
                v=-v-sq(sq(x))/24-Z*sq(x)/2-7*P/4;
            }
        }
        if(minus)val=-val;
        for(int j=0;j<2;j++){
            const T h=L+j*(pv.b+pv.c)*x-w[j].shift;
            const S &b=w[j].basis;
            if(num==0){
                int a=2-w[j].low;
                T V=val*pv.g[j];
                out[2]+=V*b[a];out[3]+=V*(b[a+1]+b[a]*h);
                out[4]+=V*(b[a+2]+b[a+1]*h+b[a]*(h*h/2+pv.s2[j]));
            }else{
                S s=mul(pv.exp(j,h,u,v,t),b);
                for(int k=w[j].low;k<5;k++)out[k]+=val*s[k-w[j].low];
            }
        }
    }
};
struct C4 {
    Dipole terms[6];
    void init(const Chart4&c,const int*o){
        for(int k=0;k<2;k++){
            int a=o[1+k],b=o[3+k],h=o[0];
            terms[3*k].set(c,o,a,b,a,b,h,false);
            terms[3*k+1].set(c,o,a,b,b,a,h,false);
            terms[3*k+2].set(c,o,a,b,h,b,a,true);
        }
    }
};
