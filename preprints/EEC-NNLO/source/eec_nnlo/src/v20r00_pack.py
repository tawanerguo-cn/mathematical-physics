"""Compress the angular Taylor sum before taking any ray finite parts."""
from v20r00_taylor import *
from v20raypush import Set,Mat,pp,ring,fkey
from flint import fmpq_mpoly_ctx as Ctx
from v20rvjet_rat import Series
from math import prod

def sumfast(W):
    pile=[]
    for t in W:
        if not t:continue
        while pile and len(t)*2>=len(pile[-1]):t+=pile.pop()
        pile.append(t)
    if not pile:return 0
    t=pile.pop()
    while pile:t+=pile.pop()
    return t

class Pack:
    def __init__(self,N,E,piv,K):
        self.N=N;self.K=K
        D,mon,J=setup(N,E,piv)
        self.D=D
        X=self.X=Set(D)
        self.size=X.n
        self.mapping=[]
        for i,L in enumerate(mon):
            if i==6 and 14 not in E or i==7 and 13 not in E:
                self.mapping.append([])
            else:
                q,u=X.product(L)
                assert q==1
                self.mapping.append([(a,h)for a,h in enumerate(u)if h])
        self.C=C=Ctx.get(tuple('v%d'%i for i in range(X.n))+('b',))
        self.B=C.gens()[-1]
        self.shift0=(0,)*X.n
        self.J=X.product(J)[1]
        self.idx=tuple(X.lookup[fkey(x)]for x in ring().gens()[:len(N)+2])
        self.compact_order=tuple(i for i,k in sorted(enumerate(X.keys),key=lambda q:-len(q[1]))if len(k)>1)
        self.rules={}
        for i in self.compact_order:
            expr=C.constant(0)
            for u,h in X.keys[i]:
                t=[0]*(X.n+1)
                for q,n in enumerate(u):
                    if n:t[self.idx[q]]=n
                expr+=C.from_dict({tuple(t):h})
            self.rules[i]=expr
        self.toseries=lru_cache(5000)(self.toseries)

    def conv(self,v,jac=False):
        out=list(self.J if jac else self.shift0)
        for i,j in enumerate(v):
            if j:
                for a,h in self.mapping[i]:out[a]+=j*h
        return tuple(out)

    def toseries(self,x,y):
        # only called on unit denominator after cancellations
        return (Series([Q(i)for i in x],prec=self.K+1)/Series([Q(i)for i in y],prec=self.K+1)).coeffs()
    def series(self,v):
        if not v:return []
        if v.v.degree()==0:return (v.u/v.v[0]).coeffs()[:self.K+1]
        return self.toseries(tuple(v.u.coeffs()),tuple(v.v.coeffs()))
    def build(self,A):
        """A[k] is a polynomial in b. Extract a common Laurent monomial."""
        if not A:return None
        e=tuple(map(min,zip(*A)))
        u={}
        for k,v in A.items():
            h=tuple(x-y for x,y in zip(k,e))
            for i,q in enumerate(v):
                if q:u[h+(i,)]=q
        return e,self.C.from_dict(u)
    def normalize(self,A):
        if not A:return None
        A=[(x,y)for x,y in A if y]
        if not A:return None
        if len(A)==1:return A[0]
        e=tuple(map(min,zip(*(k for k,v in A))))
        def parts():
            for k,v in A:
                d=tuple(x-y for x,y in zip(k,e))+(0,)
                yield v if not any(d)else v*self.C.from_dict({d:1})
        return e,sumfast(parts())

    def packed(self,T,limit,show=False):
        data=defaultdict(dict)
        for (c,P,V,u),w in T.items():
            H=2*u-len(self.N)-sum(V)
            k=self.conv((0,)*8+V+(H,-u),True)
            addto(data[c,P,u],k,w)
        total=defaultdict(list);A={}
        for (c,P,u),U in data.items():
            e,v=self.build({k:x.coeffs() for k,x in U.items()})
            for n in range(P[0],limit+1):
                k=P,u,n
                if k not in A:
                    T0={}
                    for (j,p),w in angular(self.N,P,n-P[0]).items():
                        addto(T0,self.conv(p+(0,-j)),w*(poch(u+j,-1)*b))
                    A[k]=self.build({q:self.series(w) for q,w in T0.items()})
                if A[k]:
                    f,w=A[k]
                    total[c,n].append((plus(e,f),v*w))
        if show:print('angular-polys',len(data),len(A),time.monotonic(),flush=True)
        out={}
        for t,W in total.items():
            Z=self.normalize(W)
            if not Z:continue
            e,p=Z
            if not p:continue
            p=p%(self.B**(self.K+1))
            if show:print(t,'polynomial',len(p),time.monotonic(),flush=True)
            # Replace composite letters by their positive sums when this is advantageous.
            for i in self.compact_order:
                a=self.C.gens()[i]
                if not p or p.degrees()[i]==0:continue
                U=list(self.C.gens());U[i]=self.rules[i]
                q=p.compose(*U)
                if len(q)<=len(p)*1.05:p=q
            if show:print(t,'compacted',len(p),time.monotonic(),flush=True)
            V=defaultdict(lambda:[Q(0)]*(self.K+1))
            for k,y in p.terms():V[plus(e,tuple(map(int,k[:-1])))][int(k[-1])]=y
            if V:out[t]={q:Mat([[a]for a in U])for q,U in V.items()}
        return out

def prepare_fast(N,E,piv,limit,ids,show=False):
    T=raw(N,E,limit,ids,show)
    if show:print('input',len(T),time.monotonic(),flush=True)
    U=Pack(N,E,piv,len(N)+3)
    return U.D,U.packed(T,limit,show)
