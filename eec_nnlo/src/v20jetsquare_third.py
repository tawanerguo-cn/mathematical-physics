"""Independent all-row calculation at b=1/3. There all shifted Gauss
functions of the angular average terminate, so no angular or fraction
IBP and no differential equations are required on the reference side.
"""
from functools import lru_cache
from math import factorial,comb
from time import perf_counter
from collections import defaultdict
import json
from mpmath import mp
from flint import fmpq as Q,acb as C,ctx
from v20jetsquare import geometry,tensor,groups,results
from v20jetsquare_reduce import Reduction
from v20jetsquare_numeric import functions,factor

def B(a,d):return mp.gamma(a)*mp.gamma(d)*mp.rgamma(a+d)
@lru_cache(None)
def L(kind,n,alpha,beta,A,t):
    # Integral of s^(a-1)(1-s)^(d-1)t^(c-1)(1-t)^(e-1)/(1-st)^n.
    a=alpha+3;d=beta+mp.mpf(5)/3
    c=t+mp.mpf(4)/3;k=A+t+(1 if kind==7 else 2);e=k-c
    g=a+d-c
    z=mp.gamma(c)*mp.gamma(e)*mp.gamma(d)/mp.gamma(a+d)/B(c,g)
    if a>=k:
        # Sum P(m) (c)_m/(a+d)_m by a Newton series in binomial(m,j).
        # The polynomial form also covers k=0.
        deg=a-k+n-1
        def poly(i):return (1 if n==1 else i+1)*mp.rf(i+k,a-k)
        y=mp.zero
        for j in range(deg+1):
            diff=sum((-1)**(j-i)*comb(j,i)*poly(i)for i in range(j+1))
            y+=diff*B(c+j,g-j-1)
        return z*y
    assert k==a+1 and n==1
    y=B(c-a,g)*(mp.digamma(c-a+g)-mp.digamma(g))
    y-=sum(B(c-a+j,g)/j for j in range(1,a))
    return z*y

@lru_cache(None)
def Y(kind,r,x,y,w,u):
    b=mp.one/3
    a=1+r+b;d=1+x+b;f=1+y+(-2*b if kind==7 else b)
    if kind==13:
        assert u==0
        # The last reciprocal Gamma can have a zero; avoid mp.beta's
        # exceptional-argument substitution by using rgamma explicitly.
        return B(d,f)*B(a,d+f+w)
    assert min(w,u)>=0
    return sum((-1)**(j+l)*comb(w,j)*comb(u,l)*mp.gamma(a+j)*mp.gamma(d+l)*mp.gamma(f)*mp.rgamma(3+r+x+y+j+l)
               for j in range(w+1) for l in range(u+1))
@lru_cache(None)
def moments(kind,p,q):
    P=p+1;Q=q+(1 if kind==7 else -1)
    h=mp.mpf(4)/3
    y=B(h+P,h+Q)/B(h,h)
    terms=[]
    for i in range(1+P):
        terms.append((i,y))
        y*=mp.mpf((i-P)*(i-Q))/((i+1)*(i+h))
        if not y:break
    return terms

def reference(I,J,T):
    b=mp.one/3;h=1+b;kind=I[0]
    raw=defaultdict(lambda:Q(0))
    for c,j,X,D,p,q in T:
        tag,a,M,k=geometry(I,J,X,D)
        v=Q(p,q)*Q(1,3)**j
        for (P,R,t,x0,x1,x2,z0,z1,cov),weight in tensor(kind,M,k).items():
            raw[c,tag,P,R,t,a[0]+x0,a[1]+x1,a[2]+x2,z0,z1]+=v*weight*(Q(3,8)if cov else 1)
    coeff=8*mp.exp(-mp.euler)/(h*mp.gamma(h)*mp.gamma(2*h))
    ans=defaultdict(lambda:mp.zero)
    for (c,tag,p,q,t,r,x,y,w,u),v in raw.items():
        if not v:continue
        z=mp.zero
        for j,m in moments(kind,p,q):
            if kind==13:z+=m*L(*tag,t+j)*Y(kind,r,x,y,w,u)
            else:z+=m*L(*tag,t)*Y(kind,r+j,x+j,y,w+p+1-j,u+q+1-j)
        ans[c]+=mp.mpf(str(v))*z
    return {c:w*coeff for c,w in ans.items()}

def run():
    mp.dps=65;ctx.prec=340;tic=perf_counter()
    # Stay away from removable poles in the integer-shift IBP inverses.
    b=Q(1,3)+Q(1,10**16)
    R=Reduction(point=b);F=functions(C(b),225)
    table=[]
    for i,I,J,T in groups():
        ref=reference(I,J,T)
        print('ref',i,len(ref),round(perf_counter()-tic,3),flush=True)
        out=R.assemble(i,I,J,T)
        val=defaultdict(lambda:C(0))
        for (c,j,k,l),t in out.items():
            val[c]+=C(t)*F[I[0]][j,0]*(1 if k==-1 else F[0][k][l,0])
        for c,w in sorted(val.items()):
            n=w*factor(I[0],C(b))
            v=mp.mpf(n.real.mid().str(48,radius=False))
            err=abs(v-ref[c])/(1+abs(ref[c]))
            table.append(dict(i=i,c=c,direct=str(ref[c]),nearby=str(v),error=float(err)))
            print('compare',i,c,mp.nstr(v,11),mp.nstr(ref[c],11),mp.nstr(err,4),round(perf_counter()-tic,2),flush=True)
    info=dict(scope='All rows. Direct terminating sums at b=1/3 versus canonical IBP/Frobenius at a nearby b.',
              reference='1/3',point='1/3+1e-16',records=table)
    (results/'v20jetsquare_third.json').write_text(json.dumps(info,indent=1)+'\n',encoding='utf-8')
if __name__=='__main__':run()
