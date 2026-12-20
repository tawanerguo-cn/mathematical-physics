#define V20FOUR_LIBRARY
#include "v20four.cpp"
// Local checks without any geometric integration or IR subtraction.
int main(){
    T x[6];
    while(std::cin>>x[0]>>x[1]>>x[2]>>x[3]>>x[4]>>x[5]){
        T Z[]={x[1]*x[4]-x[2]*x[3],x[0]*x[5]-x[2]*x[3],x[0]*x[5]-x[1]*x[4]};
        Result4 values[7]={};
        kernel(x,Z,values,true);
        for(auto&t:values)for(auto&q:t)for(auto c:q)std::cout<<std::setprecision(18)<<c<<" ";
        std::cout<<"\n";
    }
    // b-valued cardinal weights, including the analytically continued
    // endpoint distribution; reproduce monomials 0..n or 0..n-1.
    auto N=grid4(13,1);
    for(int rate=1;rate<=12;rate++)for(int m=0;m<=13;m++){
        long double x=0,y=0;
        for(int k=0;k<5;k++){
            x=y=0;
            for(int j=0;j<=13;j++){
                const Node4& v=N[j];
                long double t=(m==0?1:j==13?0:powl(v.x,m));
                x+=v.reg[rate][k]*t;y+=v.pole[rate][k]*t;
            }
            long double test1=powl(-(long double)rate,k)/powl(m+1,k+1);
            long double test2=m==0?(k==0?1.L/rate:0):(k==0?0:powl(-(long double)rate,k-1)/powl(m,k));
            if(m<13&&std::abs(x-test1)>5.e-11L*(1+std::abs(test1)))return 1;
            if(std::abs(y-test2)>5.e-11L*(1+std::abs(test2)))return 1;
        }
    }
}
