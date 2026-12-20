// Independent azimuthal support quadrature for PP/PG. All matrix elements
// and Mellin weights are those of the original v20pure implementation.
#include "v20pure.cpp"
namespace pureint {
constexpr T pi0=3.141592653589793238462643383279502884L;
struct Support:Rule{
    int single,method;
    const double *nodes;
    inline void circle(Event& f,T ax,T ay,T b,T cm,T sm,Jet& out,T factor,int j)const{
        // The support inequality is c+q*cos(phi-phase)>0. The
        // stationary direction for a clipped interval is computed from
        // real and imaginary parts; no branch choices of arg are needed.
        const T w=f.pg?f.W:1,s=f.pg?z*sqrt(f.t*w):0;
        const T re=w*ax-s,im=w*ay,d=sqrt(re*re+im*im);
        const T c=w*(ax*ax+ay*ay+b*b)-2*s*ax+z-w,q=2*b*d;
        if(c+q<=0)return;
        const bool cut=c<q;
        const bool gauss=cut||method>=2;
        const T end=cut?std::acos(std::clamp(-c/q,T(-1),T(1))):pi0;
        const T x0=(gauss&&d>0)?re/d:1,y0=(gauss&&d>0)?im/d:0;
        for(int i=0;i<na;i++){
            const double *row=nodes+6*i;
            const T c1=gauss?std::cos(end*row[0]):row[2],s1=gauss?std::sin(end*row[0]):row[3];
            const T mass=gauss?row[1]*(end/pi0)*factor:factor/na;
            const T xx=c1*x0,yy=s1*y0,xy=c1*y0,yx=s1*x0;
            if(single){
                if(j==1)f.angles(xx-yy,xy+yx,1,0,out,p,np,mass);
                else f.angles(1,0,xx-yy,xy+yx,out,p,np,mass);
            }else{
                f.angles(cm,sm,xx-yy,xy+yx,out,p,np,mass/2);
                f.angles(cm,sm,xx+yy,xy-yx,out,p,np,mass/2);
            }
        }
    }
    inline Jet leaf(){
        Event f(chart,z,y[0],y[1],y[2],y[3]);Jet out;
        T x[3]={f.pg?0:sqrt(f.u[0]*f.v[0]),sqrt(f.u[1]*f.v[1]),sqrt(f.u[2]*f.v[2])};
        if(single)circle(f,x[0]+x[3-single],0,x[single],1,0,out,1,single);
        else for(int k=0;k<na;k++){
            const double *g=nodes+6*k;
            const T c=g[4],s=g[5];
            circle(f,x[0]+x[1]*c,x[1]*s,x[2],c,s,out,T(1)/na,0);
        }
        return out;
    }
    Jet loop(int j){
        if(j==4)return leaf();
        Jet out;const double *a=r[j];
        for(int i=0;i<ns[j];i++,a+=6){y[j]=a[0];out.accum(loop(j+1).times(a+1));}
        return out;
    }
};
API void support(double z,int chart,const int* ns,const double*rad,int np,const double*p,
                 int na,const double* nodes,int j,int method,double* out){
    Support R;R.z=z;R.chart=chart;R.np=np;R.na=na;R.p=p;
    R.single=j;R.method=method;R.nodes=nodes;
    for(int i=0;i<4;i++){R.r[i]=rad;R.ns[i]=ns[i];rad+=6*ns[i];}
    Jet f=R.loop(0);
    for(int i=0;i<5;i++)out[i]=double(f.v[i]);
}
}
