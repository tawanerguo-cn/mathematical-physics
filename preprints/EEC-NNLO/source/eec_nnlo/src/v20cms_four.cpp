// SPDX-License-Identifier: GPL-3.0-or-later
// Appended to the existing BDK and MCFM spinor code by v20cms_four.py.
extern "C" void cfour(int n,const double *p,double *out){
    const int I[]={0,1,2,3,4,5,6},H[]={0,3,4,1,2,5,6};
    const int O[][7]={{0,1,4,3,2,5,6},{0,2,4,3,1,5,6},{0,3,2,1,4,5,6},{0,3,1,2,4,5,6}};
    const int dip[][3]={{1,3,1},{1,4,-1},{2,3,-1},{2,4,1}};
    for(int z=0;z<n;z++,p+=7,out+=7){
        Grid g={};fill(g,p[0],p[1],p[2],p[3],p[4],p[5],p[6]);
        auto &s=g.s;
        R b=(box(g,I)+box(g,H))/32,f=0,E[5]{},det=0,ds=0,gq=0,gp=0,C4=0,risk=1;
        for(auto &q:O)f+=ordered(g,q)/32;
        for(int i=1;i<=4;i++)for(int j=1;j<=4;j++)E[i]+=s[i][j];
        for(auto& d:dip){
            int i=d[0],j=d[1],w=d[2];
            R a=logl(s[i][j]),u=s[i][j]/(E[i]*E[j]);
            ds+=w*a*a;det+=w*a;gq+=w*(sq(logl(u))+2*Li(u));
        }
        for(int i=1;i<=4;i++)for(int j=i+1;j<=4;j++){
            int k=0,l=0;
            for(int h=1;h<=4;h++)if(h!=i&&h!=j){if(!k)k=h;else l=h;}
            R P=s[k][l],c=3*s[i][j]*(1-s[i][j]/(E[i]*E[j])),phi=0;
            risk=std::min(risk,std::min(P,fabsl(E[i]*E[j]-s[i][j])));
            for(auto& d:dip){
                int m=d[0],a=d[1],w=d[2];
                R t=P*s[m][a]/((s[m][k]+s[m][l])*(s[a][k]+s[a][l]));
                phi+=w*(sq(logl(t))+2*Li(t));
            }
            C4+=c;gp+=c*(ds-2*logl(P)*det-phi);
        }
        R gs=born(s[1][2],s[1][3],s[1][4],s[2][3],s[2][4],s[3][4])/32;
        out[0]=C4*b;out[1]=C4*f;out[2]=gs*gp;
        out[3]=gs*C4*(ds+R(22)/3*det-gq);
        out[4]=1;out[5]=C4;out[6]=risk;
    }
}
