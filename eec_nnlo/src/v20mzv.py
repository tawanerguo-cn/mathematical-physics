"""Regularised Drinfeld transport through weight eight and rational projection.
Products use the same shuffle and stuffle convention as v20jetpair.
"""
from functools import lru_cache
from itertools import product
from flint import fmpq_mat as Mat,fmpq as Q
import sympy as s

Z53=s.Symbol('Z53')

@lru_cache(None)
def convergent(N):
    from collections import Counter
    from moments_euler import indices,letters,stuff,shuffle
    known={():s.S.One,(0,):s.S.Zero,(1,):s.S.Zero}
    for n in range(2,N+1):
        W=[(0,)+w+(1,)for w in product((0,1),repeat=n-2)]
        B={};eq=[];idx={w:j for j,w in enumerate(W)}
        def row(d,v=0):
            assert all(w in W or not z for w,z in d.items())
            r={idx[w]:Q(int(z))for w,z in d.items()if z}
            for term in s.Add.make_args(s.expand(v)):
                if not term:continue
                p,t=term.as_coeff_Mul()
                if t not in B:B[t]=len(W)+len(B)
                r[B[t]]=Q(str(p))
            eq.append(r)
        for i in range(2,n//2+1):
            for u in product((0,1),repeat=i-2):
                u=(0,)+u+(1,)
                for v in product((0,1),repeat=n-i-2):
                    v=(0,)+v+(1,)
                    rhs=known[u]*known[v]
                    row(shuffle(u,v),rhs)
                    row({letters(t):k for t,k in stuff(indices(u),indices(v)).items()},rhs)
        if n>2:
            for u in product((0,1),repeat=n-3):
                u=(0,)+u+(1,)
                d=Counter(shuffle((1,),u))
                d.subtract({letters(t):k for t,k in stuff(indices(u),((1,1),)).items()})
                row(d)
        for u in W:
            v=tuple(1-x for x in u[::-1])
            d=Counter({u:1});d[v]-=(-1)**n
            row(d)
        row({(0,)*(n-1)+(1,):1},-s.zeta(n))
        if n==8:row({(0,0,0,0,1,0,0,1):1},Z53)
        T=Mat(len(eq),len(W)+len(B))
        for i,r in enumerate(eq):
            for j,c in r.items():T[i,j]=c
        R,m=T.rref()
        assert m==len(W)and all(R[j,j]==1 for j in range(m)),(n,m,len(W))
        for j,w in enumerate(W):
            known[w]=sum((s.Rational(str(R[j,l]))*b for b,l in B.items()),s.S.Zero)
    return known

@lru_cache(None)
def hpl(N=6):
    from moments_euler import shuffle
    base=convergent(N)
    @lru_cache(None)
    def G(w):
        if w in base:return base[w]
        if w and w[0]==1:
            D=shuffle((1,),w[1:])
            return -s.expand(sum(t*G(a)for a,t in D.items()if a!=w))/D[w]
        assert w[-1]==0 and len(w)<=N
        D=shuffle((0,),w[:-1])
        return -s.expand(sum(t*G(a)for a,t in D.items()if a!=w))/D[w]
    return G

class MZV:
    def __init__(self,N=6):
        if not 0<=N<=8:raise ValueError(N)
        self.N=N
        self.w=[k for k in (0,2,3,4,5,5,6,6,7,7,7,8,8,8,8) if k<=N]
        self.basis=[s.S.One,s.pi**2,s.zeta(3),s.pi**4,s.zeta(5),s.pi**2*s.zeta(3),s.pi**6,s.zeta(3)**2,
                    s.zeta(7),s.pi**2*s.zeta(5),s.pi**4*s.zeta(3),
                    s.pi**8,s.pi**2*s.zeta(3)**2,s.zeta(3)*s.zeta(5),Z53][:len(self.w)]
        self.r=len(self.w)
        self.base=Mat([[1]+[0]*(self.r-1)])
        self.G=hpl(N)
        self.actions={}
        for k in range(2,N+1):
            for w in product((0,1),repeat=k):
                a=self.G(w)
                if a:self.actions[w]=self.mult(k,a)
    def mult(self,k,a):
        M=Mat(self.r,self.r)
        for i,e in enumerate(self.w):
            if e+k>self.N:continue
            for t in s.Add.make_args(s.expand(self.basis[i]*a)):
                if not t:continue
                p,b=t.as_coeff_Mul()
                j=self.basis.index(b)
                assert self.w[j]==k+e
                M[i,j]=Q(str(p))
        return M
    def transport(self,M0,M1,V):
        """Canonical matrices on z in (0,1), at 0 and 1 respectively."""
        mats=(M0,M1)
        W=V
        def step(U,w):
            nonlocal W
            if w in self.actions:W=W+U*self.actions[w]
            if len(w)==self.N:return
            for i,g in enumerate(mats):
                step(g*U,(i,)+w)
        step(V,())
        return W
    def expressions(self,V):
        return [s.expand(sum(s.Rational(str(x))*y for x,y in zip(r,self.basis)))for r in V.tolist()]
    def integrals(self,M0,M1,F):
        """Top transport and the two primitives, for a triangular extension."""
        mats=(M0,M1)
        W=[Mat(F.nrows(),F.ncols())for j in range(2)]
        def step(U,w):
            for i,g in enumerate(mats):
                t=(i,)+w
                if t in self.actions:W[i]+=U*self.actions[t]
                if len(t)<self.N:step(g*U,t)
        if self.N:step(F,())
        return F+M0*W[0]+M1*W[1],W
