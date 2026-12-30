// Direct regulated kernel from 300 unexpanded trace records, L=1, J=1,2.
#include <cstdint>
extern "C" void raw(long n,const double *s,const int *diagrams,const int *kernels,double *out){
    for(long h=0;h<n;h++,s+=10,out+=2){
        double ip[32][32]={};
        int p=0;
        for(int a=1;a<=16;a*=2)
            for(int b=2*a;b<=16;b*=2)
                ip[a][b]=ip[b][a]=s[p++];
        for(int a=1;a<32;a++){
            if(!(a&(a-1)))continue;
            for(int b=1;b<=16;b*=2)
                ip[a][b]=ip[a&(a-1)][b]+ip[a&-a][b];
        }
        for(int b=1;b<32;b++){
            if(!(b&(b-1)))continue;
            for(int a=1;a<32;a++)
                ip[a][b]=ip[a][b&(b-1)]+ip[a][b&-b];
        }
        double common=1;
        for(int a=1;a<=2;a*=2)
            for(int b=4;b<=16;b*=2)common*=ip[a][b];
        double one=0,two=0;
        for(int r=0;r<300;r++){
            const int *d=diagrams+11*r;
            double u=0;
            for(int j=d[8];j<d[9];j++){
                const int *a=kernels+9*j;
                u+=a[8]*ip[d[a[0]]][d[a[1]]]*ip[d[a[2]]][d[a[3]]]
                       *ip[d[a[4]]][d[a[5]]]*ip[d[a[6]]][d[a[7]]];
            }
            double den=d[10],corr=1;
            for(int a=1;a<8;a++){
                if(a==4)continue;
                int b=d[a];double m=ip[b][b]/2;
                if(__builtin_popcount(unsigned(b))==2)den/=m;
                else corr*=2-m;
            }
            one+=u*den;
            two+=u*den*corr;
        }
        out[0]=one*common*common/(4*192);
        out[1]=two*common*common/(4*192);
    }
}
