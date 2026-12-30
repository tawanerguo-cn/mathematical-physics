"""Finite partial fractions and b-dependent integration by parts on a ray."""
from v20stage import *
from v20jetsch import summands,powers,cases,scaled
from math import comb
from collections import defaultdict

def plus(a,b):return tuple(x+y for x,y in zip(a,b))
def times(d,b):return d if b==1 else tuple(i*b for i in d)
def mul(u,v):return u[0]*v[0],plus(u[1],v[1])
def power(v,k):return v[0]**k,times(v[1],k)

class Set:
    def __init__(self,keys):
        self.keys=tuple(sorted(keys));self.n=len(self.keys)
        self.lookup={f:i for i,f in enumerate(self.keys)}
        self.one=Q(1),(0,)*self.n
    def product(self,L):
        y=Q(1);x=[0]*self.n
        for p,k in L:
            if not k:continue
            c,parts=p.factor()
            y*=c**k
            for g,l in parts:
                if g.leading_coefficient()<0:g=-g;y*=(-1)**(int(l)*k%2)
                x[self.lookup[fkey(g)]]+=int(l)*k
        return y,tuple(x)
    def input(self,I,p,J,path,col=3,q=None,scale=False):
        if q is None:q=summands(I,p,J,path,col,scale)
        U,F,W,v=powers(I,p,J,scale)
        alpha=fkey(1+ring().gens()[4])
        table={};idx=[self.lookup.get(k)for k in v]
        cache={}
        for (e,m,n,*extra),w in q.items():
            if (m,n)not in cache:
                cache[m,n]=self.product(W+[(U,m),(F,n)])
            t,l=cache[m,n];h=list(l)
            if extra:h[self.lookup[alpha]]+=extra[0]
            for j,z in enumerate(e):
                if z:h[idx[j]]+=z
            a=tuple(h)
            table[a]=table.get(a,0)+t*w
        return {k:v for k,v in table.items()if v}

class Reduction:
    def __init__(self,L,N=6):
        self.L=L;self.N=N
        self.x=Set(L.D)
        self.y=Set(L.outconn)
        self.nn=L.out.nrows()
        self.s=L.s
        self.outdim=L.E.ncols()
        self.one=self.y.one
        self.powers=[self.y.product([(a,1)])for a,b in L.F]
        self.delta={}
        for i,u in enumerate(L.F):
            for j,v in enumerate(L.F):
                if i!=j:self.delta[i,j]=self.y.product([(-delta0(u,v),1),(u[0],-1),(v[0],-1)])
        self.act=[self.x.lookup.get(f)for f in L.keys]
        self.hold=[(i,self.y.lookup[f]) for i,f in enumerate(self.x.keys)if f not in L.keys]
        self.frac=lru_cache(None)(self._apart)
        self.red=lru_cache(None)(self._red)
        self.ends=lru_cache(None)(self._ends)
        self.E=[k*L.E for k in L.blocks]
        self.H0=L.H0*L.E;self.H1=L.H1*L.E
    def _apart(self,d):
        a=[i for i,k in enumerate(d)if k<0]
        p=[i for i,k in enumerate(d)if k>0]
        if len(a)+len(p)<=1 and (not p or p[0]==0):
            i=a[0] if a else 0
            return [(i,d[i],self.one)]
        W=defaultdict(Q)
        def add(t,h):
            for i,j,u in self.frac(tuple(t)):
                v,k=mul(u,h)
                W[i,j,k]+=v
        t=list(d)
        if len(a)>=2:
            i,j=a[:2]
            t[j]+=1;add(t,power(self.delta[i,j],-1))
            t[j]-=1;t[i]+=1;add(t,power(self.delta[j,i],-1))
        else:
            j=a[0]if a else 0
            i=next(i for i in p if i!=j)
            t[i]-=1;add(t,self.delta[j,i])
            t[j]+=1;add(t,self.one)
        return [(i,j,(v,k))for (i,j,k),v in W.items()if v]

    def split(self,exps):
        d=tuple(exps[i]if i is not None else 0 for i in self.act)
        h=[0]*self.y.n
        for i,k in self.hold:h[k]=exps[i]
        P=Q(1),tuple(h)
        for x,v in zip(d,self.powers):
            if x:P=mul(P,power(v,x))
        return [(i,j,mul(P,c)) for i,j,c in self.frac(d)]

    def _ends(self,right,degree,r):
        L=self.L
        if r>=(L.r1 if right else L.r0) or r>self.N:return {}
        H=self.H1 if right else self.H0
        X=-L.right if right else L.left
        mu=self.one[1]
        if degree==0:
            return {} if iszero(H) else {(mu,r):X**r*H}
        A={}
        for key,U in self.ends(right,degree,r+1).items():A[key]=-U
        for k in range(1,degree+1):
            for j in range(1,self.s):
                q,u=power(self.delta[j,0],k if right else -k)
                for (v,l),M in self.ends(right,degree-k,r).items():
                    if l<self.N:acc(A,(plus(u,v),l+1),-q*(L.M[j]*M))
        return self.regular(A,degree,-X)

    def regular(self,A,shift,T):
        """Divide the left factor (shift+b*T) in Q[[b]]."""
        out={}
        for v,k in A:
            if k>self.N:continue
            t=A[v,k]/shift
            while k<=self.N and not iszero(t):
                acc(out,(v,k),t)
                k+=1
                if k<=self.N:t=-(T*t)/shift
        return {a:b for a,b in out.items()if not iszero(b)}

    def _red(self,i,n):
        L=self.L
        if n==-1:return {(self.one[1],0):self.E[i]}
        m=n+1
        A={}
        if i:
            assert n<-1
            c,v=power(self.delta[0,i],m)
            acc(A,(v,1),-c*self.H0)
        elif n<0:
            for (v,a),R in self.ends(False,-m,0).items():acc(A,(v,a+1),-R)
        else:
            for (v,a),R in self.ends(True,m,0).items():acc(A,(v,a+1),R)
        for j in range(self.s):
            if j==i:continue
            d=[0]*self.s;d[i]=m;d[j]=-1
            for l,k,(c,v) in self.frac(tuple(d)):
                if (l,k)==(i,n):
                    assert n>=0 and c==1 and not any(v)
                    continue
                for (u,a),T in self.red(l,k).items():
                    if a<self.N:acc(A,(plus(u,v),a+1),-c*(L.M[j]*T))
        return self.regular(A,m,L.right if n>=0 else L.M[i])

    def integrate(self,table,verbose=False):
        # Vectors: Taylor power first, connection component second.
        temp={};N=self.N
        for exps,vec in table.items():
            for i,n,(c,v)in self.split(exps):
                acc(temp,(i,n,v),vec*c)
        temp={k:v for k,v in temp.items()if not iszero(v)}
        if verbose:print('partial',len(temp),Counter((i,n)for i,n,v in temp),flush=True)
        out={}
        for (i,n,v),a in temp.items():
            for (r,m),Y in self.red(i,n).items():
                B=a*Y
                if m:
                    if iszero(B):continue
                    B=join(zero(m,B.ncols()),rows(B,range(N+1-m)))
                acc(out,plus(v,r),B)
        return {a:b for a,b in out.items()if not iszero(b)}
def iszero(z):return z==zero(z.nrows(),z.ncols())
def acc(p,k,z):
    if k in p:p[k]+=z
    elif not iszero(z):p[k]=z

def vectors(A,N):
    return {k:Mat([[p[i]]for i in range(N+1)])for k,p in A.items()if p}
def coefficients(a,V,Z,N):
    assert a.ncols()==V.nrows()
    C=a*V
    vals=[0]*(N+1)
    import sympy as s
    for i,T in enumerate(C.tolist()):
        for j,p in enumerate(T):
            k=i+Z.w[j]
            if k<=N and p:vals[k]+=s.Rational(str(p))*Z.basis[j]
    return vals
