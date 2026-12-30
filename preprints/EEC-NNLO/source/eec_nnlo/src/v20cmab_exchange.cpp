// Independent integration of the exchange moment. The first chart is in
// pair energies and the second chart integrates the original angle directly.
#define EXCH_LIBRARY
#include "exch.cpp"
Result moment(int n,int power,int mode){
    auto mt=mapped(gauss(n),power);
    Result res;
    if (!mode) {
        for(auto [t,s,wt]:mt)for(auto [g,d,wg]:mt)for(auto [r,o,wr]:mt) {
            R m=t*t*g,S=s*(s+t*d),D=t*t*d*d*r*o;
            R a=t*(s*g+d*r),b=t*(s*g+d*o),x=s+t*d*r,y=s+t*d*o;
            R Z=S*m/(a*b),H=D/(a*b);
            Node row{S,a,b,m,Z,H};
            R c=3*S*D/(x*y)*t*t*t*d*d*wt*wg*wr;
            for(auto [h,k,w]:mt) {
                row.add(Z*h,H+Z*k,c*w*Z,-1,res);
                row.add(Z+H*k,H*h,c*w*H,1,res);
            }
        }
    }else{
        for(auto [z,e,w]:mt){
            if(z==1)throw std::invalid_argument("precision");
            auto v=run(z,n,power);
            for(int j=0;j<4;j++){res.b[j]+=v.b[j]*6*z*e*w;res.l[j]+=v.l[j]*6*z*e*w;}
        }
    }
    return res;
}
int main(int argc,char **argv){
    auto res=moment(atoi(argv[1]),atoi(argv[2]),atoi(argv[3]));
    R b=0,l=0;
    for(auto x:res.b)b+=x;
    for(auto x:res.l)l+=x;
    printf("%.19Lg %.19Lg %.19Lg\n",b,l,(l-10*b/3)*2/3);
}

