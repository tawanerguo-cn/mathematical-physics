"""All triple-collinear finite angular-cap contributions in the hard-first scheme."""
import subprocess,sys,time
from functools import lru_cache
from mpmath import mp
import numpy as np
from v20np5fa_shape import fcode,records
from v20np5fa_kernels import work,root,save,load
from v20np5fa_endpoint import hard,closed

def program():
    head=r'''#include <cmath>
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <iomanip>
using T=long double;
using std::log1p;
struct Pair {T mean,logmean;};
inline T corr(T t){
    if(std::abs(t)>.005L)return (t/(1+t)-log1p(t))/(t*t);
    T q=0;
    for(int n=14;n>=2;n--)q=-T(n-1)/n-t*q;
    return q;
}
'''
    func=fcode().replace('inline T shape','inline Pair shape')
    i=func.index('return (n0*')
    func=func[:i]+r'''
    const T d=a+b,P=hi?1-p:p,R=-2*P/(d*d);
    const T x=P*(a-b)/d;
    const T u=(n0*(m+M)/(2*m*a)+n1/a+2*n2*(2*b+a)/(d*d))/(M*b*D);
    const T v=2*log1p(x)*u+2/D*((x*n0/m-R*n1-2*R*n2)/((1+x)*M)+R*R*corr(x)*n2);
    return {u,v};
}
'''
    table=[p for fl in ('q','g')for p,r,*_ in records(fl)]
    labels='constexpr int rank[18][3]={'+','.join('{%d,%d,%d}'%t for t in table)+'};'
    main=r'''
struct Val{T a,b;};
inline Val value(int i,T r,T s,T v,int hi,T g){
    const auto &P=rank[i];
    const T E[]={1,r,r*s},D=1+r+r*s;
    const T x=E[P[0]]/D,y=E[P[1]]/D,z=E[P[2]]/D;
    const T A=(P[2]<P[1]?x:0)+(P[0]<P[1]?z:0);
    const T B=((P[2]<P[1]?x*x:0)+(P[0]<P[1]?z*z:0))/(x*x+y*y+z*z);
    const auto n=shape(i,r,s,v,hi);
    const T f=i<12?x:2;
    return {f*(g*n.mean-A*n.logmean),f*(g*n.mean-B*n.logmean)};
}
int main(){
    int n;std::cin>>n;
    T x[150],w[150];
    for(int i=0;i<n;i++)std::cin>>x[i]>>w[i];
    for(int i=0;i<18;i++){
        T softA=0,softB=0,S=0,U=0;
        for(int hi=0;hi<2;hi++)for(int sh=0;sh<2;sh++)
        for(int j=0;j<n;j++)for(int l=0;l<n;l++){
            const T t=x[j],u=x[l];
            const T b=sh?t*u:t,v=(sh?t:t*u)/2,p=hi?1-v:v;
            const T s=b*b,W=4*w[j]*w[l]/(t*u)*(hi?v/p:1);
            const T g=log1p(p*p)-1.64493406684822643647L*(p/(1+p*p))*(p/(1+p*p));
            const auto A=value(i,0,s,v,hi,g),B=value(i,0,0,v,hi,g);
            const T X=A.a-B.a,Y=A.b-B.b;
            softA+=W*X;softB+=W*Y;
            for(int k=0;k<n;k++){
                const T r=x[k]*x[k];
                const auto C=value(i,r,s,v,hi,g),D=value(i,r,0,v,hi,g);
                const T h=2*w[k]*W/x[k];
                S+=h*(C.a-D.a-X);
                U+=h*(C.b-D.b-Y);
            }
        }
        std::cout<<std::setprecision(20)<<softA<<" "<<softB<<" "<<S<<" "<<U<<"\n";
    }
}
'''
    return head+func+labels+main

@lru_cache(None)
def exe():
    f=work/'v20np5fa_tricap.cpp'
    path=f.with_suffix('.exe')
    code=program()
    if not f.exists()or f.read_text(encoding='utf8')!=code or not path.exists()or path.stat().st_mtime<f.stat().st_mtime:
        f.write_text(code,encoding='utf8')
        subprocess.run(['g++','-std=c++17','-O2','-march=native','-fno-math-errno',str(f),'-o',str(path)],cwd=root,check=True)
    return path
def levels(n,power=1):
    x,w=np.polynomial.legendre.leggauss(n)
    t=(x+1)/2
    string=str(n)+'\n'+'\n'.join('%.18g %.18g'%(a**power,b*power*a**(power-1)/2)for a,b in zip(t,w))+'\n'
    text=subprocess.check_output([str(exe())],input=string.encode('ascii'),cwd=root)
    v=np.fromstring(text.decode('ascii'),sep=' ').reshape(18,4)
    assert np.isfinite(v).all()
    return v
def born(z,q,g):
    with mp.workdps(60):
        raw=[hard(mp.mpf(str(z)),k)for k in range(3)]
        shape=float(sum(v*(2*q[2]+g[3]if k==1 else q[2]+q[3]+g[2])for k,(v,a,b)in enumerate(raw)))
        ordering=float(sum((a*q[0]+b*g[0])for v,a,b in raw))
        shift=float(closed(z)['log_cap'])
    return dict(shape=shape,ordering=ordering,shift=shift,total=shape+ordering+shift)
def run(ladder,power=1):
    out=[]
    for n in ladder:
        t=time.monotonic()
        v=levels(n,power)
        q=v[:12].sum(0);g=v[12:].sum(0)
        obs={str(z):born(z,q,g)for z in (.25,.5,.75,.9,.99)}
        print(n,q,g,[round(d['total'],6)for d in obs.values()],time.monotonic()-t,flush=True)
        out.append(dict(n=n,parts=v.tolist(),q=q.tolist(),g=g.tolist(),angles=obs))
    save('tricap'+(''if power==1 else '_'+str(power)),dict(power=power,columns=['soft_marked','soft_reference','marked','reference'],levels=out))
if __name__=='__main__':run(list(map(int,sys.argv[1:]))or[10,16,24,32])
