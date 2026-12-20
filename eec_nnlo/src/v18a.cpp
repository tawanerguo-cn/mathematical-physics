static Real s(V p,V q){return (p*(1/p.e)-q*(1/q.e)).norm2()*p.e*q.e;}
static Real A(V i,V j,V k){
 Real a=s(i,k),b=s(i,j),c=s(j,k),t=a+b+c;
 return 2*a/(b*c)+(b/c+c/b)/t;
}
static Real projection(V J,V I,V G,V K,V L,int kind){
 Real a=s(I,K),b=s(I,G),c=s(G,K),S=a+b+c;
 Real x,y,z;Gg::map(b/S,c/S,a/S,x,y,z);
 V M=I*x+G*y+K*z,N=I+G+K-M;
 auto e=[&](V r,V h){return 2*s(r,h)/(s(r,J)*s(h,J));};
 Real B=e(M,N)-e(I,K)-e(M,L)-e(N,L)+e(I,L)+e(K,L);
 // C parameter /3 in the hard rest frame
 Real l=s(M,L),q=s(N,L),W=2*S*l*q/((S+l)*(l+q)*(S+q));
 Real sd=2*a/(b*c)+((a*c+c*c)/b+b*a/c+2.5L*S+.5L*c)/(S*S);
 return B*W*(kind==0?-sd*A(M,N,L)/32:A(I,G,K)*A(M,L,N)/(kind==1?32:16));
}
static void project(const event&p,Real*r){
 r[0]=r[1]=0;
 for(int j:{2,4}){
   for(int i:{0,1})r[0]+=projection(p[j],p[i],p[6-j],p[3],p[1-i],0);
   r[0]+=projection(p[j],p[0],p[6-j],p[1],p[3],1);
 }
 for(int j:{2,3})r[1]+=projection(p[j],p[0],p[4],p[1],p[5-j],2);
}
static Real sor[3];
extern "C" void addws_(Real*w){
 Real old=sums[ch][0];sums[ch][0]=0;measure(nm,mom,*w);
 sor[ch]+=sums[ch][0];sums[ch][0]=old;
}
static void value(event p,Real*r){
 memset(sor,0,sizeof(sor));Real o[22]={};eval(p,o);
 r[0]=o[0];r[1]=o[10];r[2]=sor[0];r[3]=sor[1];project(p,r+4);
}
extern "C" void pt18(Real*pp,Real*r){event p;memcpy(p.data(),pp,sizeof(p));value(p,r);}
extern "C" void run18(int count,double cut,double *x,double *out){
 auto r=histories(NLEG);
 for(int z=0;z<count;z++,x+=9,out+=8){
    event p={};Inv s={};
    draw(p,x,r);Real m=s.fill(p,NLEG),inv=0;
    out[0]=m;if(!(m>cut))continue;
    for(const auto &g:r)inv+=g.density(NLEG,s);
    inv*=(1-wmix)/r.size();
    for(auto& h:gc)inv+=wmix/4*h.density(s);
    Real jac=1/inv;
    out[1]=jac;
    Real val[6];value(p,val);
    if(twirl(p,s,m)){
     Real alt[6];value(p,alt);
     for(int k=0;k<6;k++)val[k]=(val[k]+alt[k])*.5L;
    }
    for(int k=0;k<6;k++)out[k+2]=jac*val[k];
 }
}
