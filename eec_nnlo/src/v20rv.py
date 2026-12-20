"""Contribution of all single-scale 1+3 RV rows measured *within* the triplet."""
from collections import defaultdict
from functools import lru_cache
from itertools import combinations
from math import prod
from flint import arb
import time
from v20rv_table import read, simple, root
from v20rv_fuchs import C,gauss,ctx,half
# Powers are pairs (integer, coefficient of b). Neutral shifts are ordinary integers.
def bump(p,n):return p[0]+n,p[1]
def num(p,b):return p[0]+b*p[1]
def rows(b,table):
    h=1+b
    D=2*h+2
    @lru_cache(None)
    def G(i,j):return (i+b*j).gamma()
    @lru_cache(None)
    def scale(n,m,a):
        k=n-2-m
        return (G(k,-1)*G(1+a[0]-k,1)*G(1+a[n-1]-k,1)
                *prod(G(i+1,0) for i in a[1:n-1])/G(n+sum(a)-2*k,2))
    out=defaultdict(lambda:defaultdict(lambda:C(0)))
    for c,k,m,a,p,t,g,d,w in table:
        if not simple(k):continue
        W=w*D**d*scale(len(k)+1,m,a)
        P=[(x,0)for x in p]
        if k==(3,): G0=(g-m,-1)
        else: G0=(g,0); P[0]=(p[0]+len(k)-1-m,-1)
        # pair i,j, third leg l. Cross edge can meet i or l after exchange.
        for i,j in combinations(range(3),2):
            l=3-i-j
            if t==j:i,j=j,i
            F,M,N=P[2-l],P[2-j],P[2-i]
            assert sum(x[0] for x in [F,M,N,G0])==2
            if t==l and N<M:M,N=N,M
            out[F,M,N,G0,t==l][c]+=W
    return out

def masters(b,rr):
    h=1+b
    eta=2*h+1
    out=defaultdict(lambda:defaultdict(lambda:C(0)))
    for (F,M,N,G,third),data in rr.items():
        m,n,g=[num(p,b) for p in (M,N,G)]
        def add(w,j,l,a,d,e,dm=0,dn=0,dg=0):
            # w * (eta)_j * u^l (1-u)^a r^d (1-r)^e K^(-eta-j).
            if not w:return
            m0,n0=sorted([bump(M,dm),bump(N,dn)])
            D=(F,m0,n0,bump(G,dg),j,l,a,d,e)
            for c,v in data.items():out[D][c]+=w*v
        if third:
            add(h,0,0,0,0,0)
            add(-g*(g+1),1,1,0,1,1,dg=2)
            add(-g*m,1,1,0,1,1,dm=1,dg=1)
            add(-g*n,1,1,0,1,1,dn=1,dg=1)
            add(-m*n,1,1,0,1,1,dm=1,dn=1)
        else:
            add(C(1),1,0,1,0,1)
            add(g,1,0,1,1,1,dg=1)
            add(n,1,0,1,1,1,dn=1)
    return out

def kernel(b,order):
    h=1+b;eta=2*h+1
    @lru_cache(None)
    def V(F,M,N,G,j):
        f,m,n,g=[num(p,b)for p in (F,M,N,G)]
        k=eta+j-f
        d=m+n+g
        # Gamma(eta) from the measurement and the (eta)_j from differentiation included.
        fac=(k-m).gamma()*(k-n).gamma()*k.rgamma()*g.rgamma()
        H=gauss(m,k-n,k).wt(0,m-k)
        return fac,H.euler(2*k-d,g,order),k,d
    @lru_cache(None)
    def R(F,M,N,G,j,r,e):
        fac,v,k,d=V(F,M,N,G,j)
        L=h-d+r+k;H=h+e
        w=v.flip().wt(0,k-L-H).euler(L,H,order)
        return fac,w.flip(),L-k-num(F,b)
    def evaluate(F,M,N,G,j,l,a,r,e):
        fac,v,t=R(F,M,N,G,j,r,e)
        power=t+l
        Z=v.wt(0,a).euler(eta+power+half**(4*order//5),4*h-1,order)
        return fac,Z,power
    return evaluate,V,R

def norm(b):
    h=1+b
    return (-3*arb.const_euler()*b).exp()*(C.pi()*b).cos()*h.rgamma()*(4*h-1).rgamma()/(2*h)
def raw(b,angles,order,table,verbose=False,only=None):
    start=time.time()
    F,V,R=kernel(b,order)
    A=rows(b,table)
    B=masters(b,A)
    if verbose:print(len(A),'rows',len(B),'masters',flush=True)
    vals=defaultdict(lambda:defaultdict(lambda:C(0)))
    for index,(M,D) in enumerate(B.items()):
        if only and only not in D:continue
        w,Y,t=F(*M)
        if not Y.v[0,0].is_finite():raise ArithmeticError(M)
        if 'C_parameter' in angles:
            v=6*w*Y.beta(2+b+t,2+b,order+24)
            for c,x in D.items():vals['C_parameter'][c]+=v*x
        for s,y in Y.values([s for s in angles if s!='C_parameter'],order).items():
            v=w*C(s)**t*y
            for c,x in D.items():vals[s][c]+=v*x
        if verbose and index%50==0:print(index,time.time()-start,flush=True)
    if verbose:print(V.cache_info(),R.cache_info(),time.time()-start,flush=True)
    out={}
    for s,q in vals.items():
        v=norm(b)
        if s!='C_parameter':
            t=C(s)
            v*= (t*(1-t))**b
        out[s]={c:v*y for c,y in q.items()}
    return out
if __name__=='__main__':
    ctx.prec=196
    data=read()
    b=C('.018')
    X=raw(b,['.5'],50,data,True)
    for i,j in X['.5'].items():print(i,j.str(14))

