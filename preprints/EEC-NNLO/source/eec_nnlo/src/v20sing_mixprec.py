"""High-precision fallback near coinciding mixed-box Gram boundaries.
The generated Python expressions are identical to the fixed BDK rules
used for the exact four-node angular integral."""
from v20sing_mixfast import C,code
from flint import arb as R,acb as Z,ctx
from types import SimpleNamespace
from math import sqrt,atan,pi
from functools import lru_cache
import re
def Li(r):return Z(1-r).polylog(2).real
def bar(q):return q.conjugate()
def logl(q):return q.log()
def L0(r):return r.log()/(1-r)
def L1(r):return (1+L0(r))/(1-r)

@lru_cache(None)
def get_kernel():
    src=code().splitlines()
    out=['def kernel(M,s,dirs):',' t=[[None]*4 for j in range(3)]',' F=[[None]*4 for j in range(3)]']
    lines=' '
    for v in src:
        if 'for(int ax='in v:
            out.append(' for ax,(a,b) in enumerate(dirs):')
            lines='  '
        if not ('const auto' in v or 'TT[ax]' in v):continue
        v=v.replace('const auto','').replace('TT[','t[').replace('FF[','F[')
        v=re.sub(r'([abs])\[(\d)\]\[(\d)\]',r'\1[\2,\3]',v)
        out.append(lines+v.strip())
    out.append(' return t,F')
    aux={}
    exec(compile('\n'.join(out),'<v20sing mixed box>','exec'),globals(),aux)
    return aux['kernel']

def rule(F):
    P=R.pi()
    U=list(map(float,F))
    for j in range(4):
        L,H=0.,1.e10
        g=pi*(j+.5)
        for b in range(85):
            c=.5*(L+H)
            if sum(atan(p*c)for p in U)<g:L=c
            else:H=c
        v=R(c)
        # Newton at the midpoint, then evaluate the weight with ball arithmetic.
        for b in range(4):
            rhs=sum((p*v).atan()for p in F)-P*(j+.5)
            der=sum(p/(1+(p*v)**2)for p in F)
            v=(v-rhs/der).mid()
        der=sum(p/(1+(p*v)**2)for p in F)
        yield (1-v*v)/(1+v*v),2*v/(1+v*v),2/(1+v*v)/der

def one(point,z,dps=62):
    ctx.dps=dps
    A,B,r=map(R,map(float,point[:3]))
    d=B-A;rem=r-B;a0=A-1;b0=B-1
    l=R(float(z))/(1-R(float(z)))
    S=l.sqrt();T=l+r*A
    y=rem/r;v=l*d/(r*T);e=A*rem/T
    h=(r-A)*l/(r*T);j=B/r;H=l*A*rem/(r*r*T)
    D=((h-j)**2+4*H).sqrt()
    aa=(h+j+D)/2;bb=v/aa;ee=e/(1-bb)
    I=-(2*(Li(ee)-Li(1-bb))+v.log()*(ee/(1-bb)).log())/D
    def hard(t):
        return -Li(v/t)-Li(1/t)-(e/t).log()**2/2+(e/v).log()*e.log()/2+((e-v-1)/2+v/t)*I
    E=-Li(v/h)-Li(1/h)-Li(v/j)-Li(1/j)+Li(v/(h*j))-(h/j).log()**2/2
    M=SimpleNamespace(h=h,j=j,I=I,E=E,Br=hard(h),Bu=hard(j))
    L0=(1+A)**2+d*T/r;L1=a0**2+d*T/r
    a=l*d*rem/(r*r);b=A*d/(r*r*T)
    q1=A*b0**2/B+d*rem/(B*r)
    roots=[(L1/L0).sqrt()]*3+[abs((r+l)/(r-l)),abs(a0/(1+A)),abs(b0/(1+B)),
        ((a+b*(r+l)**2+e*L1)/(a+b*(r-l)**2+e*L0)).sqrt(),(q1/(q1+4*A)).sqrt()]
    kernel=get_kernel()
    ans=R(0);J=Z(0,1);m=J/R(2).sqrt()
    for u,w,W in rule(roots):
        t=Z(u,w);tc=bar(t)
        L=L1+2*A*(1+u)
        x=d*(1+l)/(r*L)
        f1=(d/(r*L)).sqrt()
        f=[None,Z(f1),(-A-(A*B+l*d/r)*tc)/(T*L).sqrt(),Z(y.sqrt()),Z(S*(A/(r*T)).sqrt()),0,0]
        g=[None,S*t*f1,S*(1+A*tc)/(T*L).sqrt(),Z(0),Z((A*r/T).sqrt()),0,0]
        dirs=[];s={}
        for ax in ((J,0,0,J),(0,J,J,0),(m,-m,m,m)):
            f[5],g[5],f[6],g[6]=ax
            ab={};bb={}
            for i in range(1,7):
                for k in range(i+1,7):
                    p=f[i]*g[k]-f[k]*g[i]
                    q=bar(p) if i<5<=k else -bar(p)
                    ab[i,k]=p;ab[k,i]=-p;bb[i,k]=q;bb[k,i]=-q
                    s[i,k]=s[k,i]=-(p*q).real
            dirs.append((ab,bb))
        TT,FF=kernel(M,s,dirs)
        def comb(F):return 2*F[2]-F[0]+F[1]
        val=R(0)
        for T0,U0 in zip(zip(*TT),zip(*FF)):
            val+=(U0[0]*bar(T0[0])+U0[1]*bar(T0[1])+comb(U0)*bar(comb(T0))/2).real
        ans+=W*x**3*y/v*val/8
    out=4*A*l*l*rem/(r*r*r*T*T*T)*ans
    if not out.is_finite():raise ArithmeticError('singular high-precision sample')
    return float(out)
if __name__=='__main__':
    import time
    from v20sing_mixfast import stable
    for p in [(.5,.8,1.22),(.00000021496,(1-.00137048904)*3734.93753190974,3734.93753190974)]:
        st=time.time()
        a,b,r=p
        print(p,one(p,.37),time.time()-st,stable([a,b,r,b-a,r-b,a-1,b-1],.37,'long')[0,1])
