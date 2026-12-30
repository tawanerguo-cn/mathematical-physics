"""Ordered angular triple with max(theta_12^2,theta_23^2) as outer scale."""
from v20np5fa_kernels import t,load,save,root,work
from itertools import permutations
from functools import lru_cache
from flint import fmpq_mpoly_ctx as Ctx
from math import prod
import subprocess,numpy as np,sys,time
C=Ctx.get(('r','s','p','k'))
r,s,p,k=C.gens()
def data(fl):
    a=load('kernels')[fl]
    N,D=map(t.read,a)
    if fl=='g':N=-N
    e=max(int(i[5]+i[6])for i,w in N.terms())
    d=3 if fl=='q' else 4
    return [(int(i[2]),int(i[4]),int(i[5]),int(i[6]),w)for i,w in N.terms()],e,d
@lru_cache(None)
def records(fl):
    P,e,d=data(fl)
    groups=[]
    for perm in permutations(range(3)):
        if fl=='g'and perm[0]>perm[2]:continue
        X,Y,Z=[(C.constant(1),r,r*s)[a]for a in perm]
        S=X+Y+Z
        for rev in range(2):
            a=X*Y*(1 if rev else p*p);c=Y*Z*(p*p if rev else 1)
            M=a+c+X*Z*((1-p)**2+2*k*p)
            N=sum(w*a**i*c**j*X**l*Y**m*S**(e-l-m)*M**(d-i-j)for i,j,l,m,w in P)
            D=16*c*(Y+Z)**2*S**(e-2) if d==3 else 8*a*c*(X+Y)**2*(Y+Z)**2*S**(e-4)
            # Strip the common energy scale of M before cancelling all remaining flats.
            assert not M%r
            D*=r*r;M=M/r
            g=N.gcd(D);N/=g;D/=g
            assert not any(i[2] or i[3]for i,w in D.terms())
            assert D.subs({0:0,1:0})
            groups.append((perm,rev,M,N,D))
    return groups
def horner(P,names='rspk'):
    terms={tuple(map(int,h)):q for h,q in P.terms()}
    def rec(dic):
        if not dic:return '0'
        if len(dic)==1 and not any(next(iter(dic))):
            a=next(iter(dic.values()))
            return str(int(a.p))+'.L' if a.q==1 else '(%s.L/%s)'%(a.p,a.q)
        j=max(range(4),key=lambda i:sum(int(h[i]>0)for h in dic))
        x={};y={}
        for h,a in dic.items():
            if h[j]:
                z=list(h);z[j]-=1;x[tuple(z)]=a
            else:y[h]=a
        return '('+names[j]+'*'+rec(x)+('+'+rec(y)if y else '')+')'
    return rec(terms)
def fcode():
    out=['inline T shape(int i,T r,T s,T p,int hi){','T m,M,n0,n1,n2,D;','switch(i){']
    idx=0
    for fl in ('q','g'):
        for perm,rev,M,N,D in records(fl):
            out.append('case %d:{'%idx)
            a0=M.subs({3:0});a1=M.subs({3:2})
            # The azimuth enters only through k=1+cos(phi).
            assert N.degrees()[3]<=2
            tri=[C.from_dict({(*h[:3],0):w for h,w in N.terms()if h[3]==l})for l in range(3)]
            def emit(vals):
                return '\n'.join(f'{v}={horner(w)};'for v,w in zip(('m','M','n0','n1','n2'),vals))
            vals=[a0,a1,*tri]
            out.extend(['D='+horner(D)+';','if(!hi){',emit(vals),'}else{',emit([w.compose(r,s,1-p,k)for w in vals]),'}','break;}'])
            idx+=1
    out+=['default: std::abort();}','T a=std::sqrt(m),b=std::sqrt(M);',
          'return (n0*(m+M)/(2*m*a)+n1/a+2*n2*(2*b+a)/((a+b)*(a+b)))/(M*b*D);','}']
    return '\n'.join(out)
if __name__=='__main__'and '--inspect'in sys.argv:
    for fl in ['q','g']:
        for perm,rev,M,N,D in records(fl):
            print(fl,perm,rev,len(M),len(N),len(D),flush=True)
    print(len(fcode()))


def fullcode():
    base=(root/'src/v20four.cpp').read_text(encoding='utf8').split('struct Image')[0]
    base=base.replace('#include "kernels.hpp"','').replace('#include "v4b_poly.hpp"','')
    labels=[p[0][0] if fl=='q' else 3 for fl in ('q','g') for p in records(fl)]
    return '#define EXTENDED\n'+base+fcode()+'\nconstexpr int labels[]={'+','.join(map(str,labels))+r'''};
inline S exp4(T x){
    const T h=x*x/2;
    return {1,x,h,h*x/3,h*h/6};
}
int main(int argc,char**argv){
    if(argc==1){
        int i,hi; T r,s,p;
        while(std::cin>>i>>r>>s>>p>>hi)
            std::cout<<std::setprecision(20)<<shape(i,r,s,p,hi)<<"\n";
        return 0;
    }
    int n=std::atoi(argv[1]),m=std::atoi(argv[2]);
    int sumcap=argc>4?std::atoi(argv[4]):0;
    tiny=std::strtold(argv[3],nullptr);
    auto nodes=grid4(n,m);
    for(int i=0;i<18;i++){
        const int head=labels[i];
        S sum{};
        for(int hi=0;hi<2;hi++)for(int sh=0;sh<2;sh++){
            const int a=head==1||head==2?2:4,c=head==2?0:4,d=head==3?6:4;
            const int f=hi?0:2;
            const int b=c+f,g=sh?c:f;
            const int shift=int(!b)+int(!g);
            for(int j=0;j<=n;j++)for(int l=0;l<n+int(b>0);l++){
                const auto &R=nodes[j],&V=nodes[l];
                auto U=mul(R.pole[a],b?V.pole[b]:V.reg[0]);
                T r=R.x,t=V.x;
                T A=R.jac*V.jac*(head==3?4:2)/(b?1:t);
                for(int k=0;k<n+int(g>0);k++){
                    const auto&W=nodes[k];
                    T u=W.x,w=sh?t*u:t,s=w*w,v=(sh?t:t*u)*.5L;
                    T p=hi?1-v:v;
                    T S0=1+r*(1+s),X=head==3?1:head==0?1/S0:head==1?r/S0:r*s/S0;
                    T L=a*(std::log(r)-R.logt)+c*std::log(w)-d*std::log(S0)+2*std::log(p)-b*V.logt-g*W.logt;
                    if(sumcap)L-=2*std::log(1+p*p);
                    if(sumcap==2)L+=3.28986813369645287294L*sq(p/(1+p*p));
                    T N=shape(i,r,s,v,hi);
                    if(!(N>=0&&std::isfinite(N))) {
                        std::cerr<<"bad "<<i<<" "<<j<<" "<<l<<" "<<k<<" "<<hi<<" "<<sh<<" "<<N<<" "<<r<<" "<<s<<" "<<v<<"\n";
                        return 1;
                    }
                    T fac=A*W.jac*X*N*(hi?v/p:1)/(g?1:u);
                    auto Q=mul(mul(U,g?W.pole[g]:W.reg[0]),exp4(L));
                    for(int k=shift;k<5;k++)sum[k]+=fac*Q[k-shift];
                }
            }
        }
        for(T t:sum)std::cout<<std::setprecision(20)<<t<<" ";
        std::cout<<"\n";
    }
}
'''
@lru_cache(None)
def executable():
    work.mkdir(parents=True,exist_ok=True)
    fn=work/'v20np5fa_shape.cpp';exe=fn.with_suffix('.exe')
    code=fullcode()
    if not fn.exists() or code!=fn.read_text(encoding='utf8')or not exe.exists() or fn.stat().st_mtime>exe.stat().st_mtime:
        fn.write_text(code,encoding='utf8')
        subprocess.run(['g++','-std=c++17','-O2','-march=native','-fno-math-errno','-Isrc',str(fn),'-o',str(exe)],cwd=root,check=True)
    return exe
def run(n,m=2,tiny=1e-16,sumcap=0):
    start=time.monotonic()
    v=np.fromstring(subprocess.check_output([str(executable()),str(n),str(m),str(tiny),str(sumcap)]).decode(),sep=' ').reshape(18,5)
    w=np.array([v[:12].sum(0),v[12:].sum(0)])
    print('shape',n,m,tiny,round(time.monotonic()-start,2),w,flush=True)
    save(('shapeneutral_'if sumcap==2 else 'shapesum_'if sumcap else 'shape_')+'%d_%d_%s'%(n,m,tiny),dict(n=n,m=m,tiny=tiny,sumcap=sumcap,series=w.tolist(),parts=v.tolist()))
    return w
if __name__=='__main__':
    for arg in sys.argv[1:]:
        if arg.startswith('--'):continue
        n,m,*rest=arg.split(',')
        run(int(n),int(m),*map(float,rest))

