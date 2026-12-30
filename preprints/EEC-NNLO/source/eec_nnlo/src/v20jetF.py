"""q->4 FFf, I=(15,) or (15,15). Orthogonal-pair subtable."""
from v20jet4 import series,results
from v20rv_fuchs import gauss,C,B,half,ctx
from flint import arb as R
from collections import defaultdict,Counter
from functools import lru_cache
from itertools import product
from math import factorial
import json,time

def table(orth=True):
    for I,J,T in series():
        if I not in ([15],[15,15]):continue
        for c,b,X,D,p,q in T:
            if c!=3 or (min(D[:4])>=0)!=orth:continue
            yield len(I),tuple(J),tuple(X),tuple(D),b,p,q

def ortho(D,h,e):
    """Average the remaining positive powers, relative to the base Gaussian."""
    lines=[(i//2,2+i%2)for i,m in enumerate(D[:4])for _ in range(m)]
    assert len(lines)<=2
    shape=(h+e,h+D[4],h)
    def line(a,b,r):
        # monomial in x0,x1,x2,x3,Q01,Q23 and its sign
        if r==2:return (0,0,0,0,-1,-1),1
        k=[0]*6
        i,j=a[r],b[r]
        k[4+r]-=1
        if i==j:
            k[i]-=1
            k[i^1]+=1
        return tuple(k),1 if i==j else -1
    if not lines:
        yield (0,)*6,1
    elif len(lines)==1:
        for s in range(3):
            yield line(lines[0],lines[0],s)[0],shape[s]
    else:
        a,b=lines
        for s,t in product(range(3),repeat=2):
            u=line(a,a,s)[0]
            v=line(b,b,t)[0]
            yield tuple(i+j for i,j in zip(u,v)),shape[s]*(shape[t]+int(s==t))
            if s<t:
                u,p=line(a,b,s)
                v,q=line(a,b,t)
                yield tuple(i+j for i,j in zip(u,v)),2*p*q*shape[s]*shape[t]/h

def gaussian(n,D,b):
    h=1+b
    e=n-3*h-sum(D)
    m=D[4]
    y=(h+e).gamma()*(h+m).gamma()*h.rgamma()**2
    for u,w in ortho(D,h,e):
        yield e,m,u,w*y

def val_orth(b,T,N=100):
    h=1+b
    @lru_cache(None)
    def beta(a,c):
        return B(a[0]+a[1]*b,c[0]+c[1]*b)
    @lru_cache(None)
    def extra(a,c,d,e):
        A,W,D,E=[v+t*b for v,t in (a,c,d,e)]
        return B(A,W)*gauss(1,A,A+W).beta(D,E,N)
    def add(x,y,z=0,s=0):
        return x[0]+y[0]+z,x[1]+y[1]+s
    @lru_cache(None)
    def scalar(J,u,ei,m,X):
        P=[(X[i]+1+int(i<2)+u[i]-(ei if i<2 else m),4 if i<2 else 1) for i in range(4)]
        A=add(P[0],P[1],ei+u[4]-J.count(3),-3)
        B1=add(P[2],P[3],m+u[5]-J.count(12))
        if 7 in J:
            return beta(P[0],P[1])*extra(B1,A,P[3],P[2])
        if 13 in J:
            return beta(P[2],P[3])*extra(A,B1,P[1],P[0])
        assert all(m in (3,12) for m in J)
        return beta(P[0],P[1])*beta(P[2],P[3])*beta(A,B1)
    @lru_cache(None)
    def ang(n,D):return list(gaussian(n,D,b))
    out=defaultdict(lambda:C(0))
    for n,J,X,D,l,p,q in T:
        for e,m,u,w in ang(n,D):
            v=scalar(J,u,n-3-sum(D),m,X)
            out[n,J]+=v*w*p/q*b**l
    factor=8*(-3*R.const_euler()*b).exp()/h
    return {k:v*factor for k,v in out.items()}

def circle(T,fn,n,r,N):
    ans=defaultdict(lambda:[R(0)]*7)
    for j in range(n//2+1):
        b=C(r)*(C(2*j)/n).exp_pi_i()
        val=fn(b,T,N)
        for key,v in val.items():
            assert v.is_finite(),(key,v)
            for k in range(7):
                ans[key][k]+=(b**(5-k)*v).real*(1 if j in (0,n//2) else 2)/n*(-1)**(5-k)
    for n in (1,2):
        ans[n,'all']=[sum(z)for z in zip(*(v for k,v in ans.items()if k[0]==n))]
    ans[0,'total']=[a+b for a,b in zip(ans[1,'all'],ans[2,'all'])]
    return ans

if __name__=='__main__':
    ctx.prec=206
    T=list(table())
    print(len(T),Counter((n,J)for n,J,*_ in T))
    st=time.monotonic()
    V=val_orth(C('.038'),T)
    print({k:a.str(10)for k,a in V.items()},time.monotonic()-st)
