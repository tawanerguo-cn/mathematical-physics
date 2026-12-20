// Two emissions sampled logarithmically in the antenna-rest energy.
// x=sin^2(pi*t/2) treats both collinear endpoints symmetrically.
struct Soft {
 int g,h,k;
 static constexpr Real lo=1.e-5L;
 static void insert(event &p,Step d,double t,double u,double v){
   Real r=lo*expm1(t*log1p(1/lo)),c=sin(M_PI*u/2);c*=c;
   Real y=r*c,z=r*(1-c)/(1-y);
   d.emit(p,sqrt(y),sqrt(z),v,2);
 }
 static Real remove(Inv &f,Step d,int l,int m=-1){
   auto [i,j,k]=d;
   auto &s=f.s;
   Real A=s[i][j],B=s[j][k],S=A+B+s[i][k];
   Real r=(A+B)/S;
   d.density(f,2,l,m);
   return 1/(M_PI*sqrt(A*B)*(lo+r)*log1p(1/lo));
 }
 void emit(event&p,const double*x)const{
    p[0]={0,0,.5,.5};p[1]={0,0,-.5,.5};
    Step{0,g,1}.emit(p,x[1],x[2],0,2);
    insert(p,Step{0,h,1},x[3],x[4],x[5]);
    insert(p,Step{0,k,1},x[6],x[7],x[8]);
 }
 Real density(Inv f)const{
    Real t=remove(f,Step{0,k,1},g,h);
    t*=remove(f,Step{0,h,1},g);
    return t*Step{0,g,1}.density(f,2);
 }
};
static constexpr Soft soft[6]={{2,3,4},{2,4,3},{3,2,4},{3,4,2},{4,2,3},{4,3,2}};
