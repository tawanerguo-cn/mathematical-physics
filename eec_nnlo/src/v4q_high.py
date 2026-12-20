"""Independent tensor-level checks in D=10,12 after dividing the common Gamma(eps).
Direct simplex integration polynomial by polynomial, without any Gram inverse.
"""
from functools import lru_cache
from itertools import combinations
from math import factorial,prod
from collections import Counter,defaultdict
from flint import fmpq_mpoly_ctx
from v4q_ibp import F,ROOT,Reduction,EDGES,point,POINTS,load
import json

C=fmpq_mpoly_ctx.get(('x','y','z','u','v'))
X=C.gens()
@lru_cache(None)
def simplex(e,n):
    return F(prod(factorial(i) for i in e),factorial(n+sum(e)-1))

class Direct:
    def __init__(self,S,H):
        self.H=H
        self.ep=F(2-H)
        self.S=S
        self.m={k:sum((s for s,(i,j) in zip(S,EDGES) if k>>i&1 and k>>j&1),F(0)) for k in range(16)}
        for key in ('arguments','master','average','tensor','weight'):
            setattr(self,key,lru_cache(None)(getattr(self,key)))
    def arguments(self,M):
        n=len(M)
        Fp=sum(X[i]*X[j]*self.m[M[i]^M[j]] for i,j in combinations(range(n),2))
        # -2 P(x).p and P(x)^2
        v=[-sum(X[j]*s for j,t in enumerate(M) for s,e in zip(self.S,EDGES)
                if i in e and t>>(sum(e)-i)&1) for i in range(4)]
        w=sum(X[j]*self.m[t] for j,t in enumerate(M))-Fp
        return Fp,w,v
    def weight(self,n,k):
        t=n-2-k
        if t>=0:return prod((self.ep+i for i in range(t)),start=F(1))
        return 1/prod(self.ep+i for i in range(t,0))
    def integrate(self,Fp,n,k,x):
        g=Fp**(self.H+k-n)*x
        return sum((a*simplex(tuple(map(int,e)),n) for e,a in g.terms()),F(0))*self.weight(n,k)
    def master(self,key):
        if len(key)==2:
            M=(0,key[1]);n=2
            Fp=X[0]*X[1]*self.m[key[1]]
        elif len(key)==4:
            n=3
            Fp=sum(X[i]*X[j]*self.m[t] for (i,j),t in zip(combinations(range(3),2),key[1:]))
        else:
            M=key[1:];n=len(M)
            Fp=self.arguments(M)[0]
        return (-1)**key[0]*self.integrate(Fp,n,key[0],C.constant(1))
    def average(self,M,r,I,k):
        Fp,w,v=self.arguments(M)
        return self.integrate(Fp,len(M),k,prod((v[i] for i in I),start=w**r))
    def tensor(self,M,r,I,k=0):
        # Heat-kernel expansion exp(t d^2/4) on the numerator, t^k times weight.
        z=self.average(M,r,I,k)
        if r:z+=r*(self.H+r+len(I)-1)*self.tensor(M,r-1,I,k+1)/(k+1)
        for i,j in combinations(range(len(I)),2):
            if I[i]==I[j]:continue
            c=self.m[(1<<I[i])+(1<<I[j])]
            rest=I[:i]+I[i+1:j]+I[j+1:]
            z+=c*self.tensor(M,r,rest,k+1)/(k+1)
        return z

def shapes(obj):
    allset=set()
    for c,d,m,ts in obj['rows']:
        e=set(tuple((t[3] if len(t)==4 else t[3:])[6:]) for t in ts)
        for t in e:allset.add((tuple(m),t[0],tuple(i for i,j in enumerate(t[1:]) for _ in range(j))))
    return allset
def check(sets,Hs,S):
    r=Reduction(S)
    stats=Counter()
    evs=[Direct(S,H) for H in Hs]
    for M,b,I in sorted(sets):
        tab=r.tensor(M,b,I)
        for ev in evs:
            q=sum((a(ev.ep)/d(ev.ep)*ev.master(k) for k,(a,d) in tab.items()),F(0))
            p=ev.tensor(M,b,I)
            assert p==q,(M,b,I,p,q,ev.H)
        stats[len(M),2*b+len(I)]+=1
    return sorted([n,r,count] for (n,r),count in stats.items())
if __name__=='__main__':
    q=shapes(load('q_kernel'))
    g=shapes(load('g_kernel'))
    S=point(POINTS[2])
    result=dict(D=[10,12],S=list(map(str,S)),q=len(q),g=len(g),union=len(q|g),shapes=check(q|g,[5,6],S))
    print(result)
    (ROOT/'results/v4q_high.json').write_text(json.dumps(result,indent=2)+'\n')
