"""Forward partial fractions with cancellation of common denominators.

A coefficient is a polynomial in the unintegrated variables and b,
over a product of the base letters. Rows share the exponent vector.
"""
from v20raypush import Reduction,Set,Mat,Q,pp,ring,deg,plus,zero,iszero,acc,power
from v20r00_pack import sumfast
from functools import lru_cache
from collections import defaultdict
from flint import fmpq_mpoly_ctx as Ctx
import time

C=Ctx.get(('f','t','p','a','c','d','e','b'))
b=C.gens()[-1]
@lru_cache(8000)
def mon(k,h):
    p=C.from_dict({u[:7]+(0,):v for u,v in k})
    return p**h
def mult(u,p,keys):
    for k,i in zip(keys,p):
        if i:u=u*mon(k,i)
    return u
def add(p,q):return tuple(map(sum,zip(p,q)))
def rational(W,Y,cancel=True):
    if not W:return None
    if len(W)==1:return W[0]
    keys=Y.keys
    lo=tuple(map(min,zip(*(k for k,x in W))))
    u=sumfast(mult(x,tuple(i-j for i,j in zip(k,lo)),keys)for k,x in W)
    if not u:return None
    if cancel:
        g=list(lo)
        for j,k in enumerate(keys):
            if g[j]>=0:continue
            f=mon(k,1)
            for _ in range(-g[j]):
                h,r=divmod(u,f)
                if r:break
                u=h;g[j]+=1
        lo=tuple(g)
    return lo,u

def convert(T,Y):
    W=defaultdict(lambda:defaultdict(dict))
    for k,A in T.items():
        p=[];t=[0]*7
        for i,e in zip(Y.keys,k):
            if e>0 and len(i)==1:
                for j,m in enumerate(i[0][0][:7]):t[j]+=e*m
                p.append(0)
            else:p.append(e)
        v=tuple(p)
        for j,row in enumerate(A.tolist()):
            for l,h in enumerate(row):
                if h:W[l][v][tuple(t)+(j,)]=h
    result={}
    for l,X in W.items():
        V=rational([(q,C.from_dict(g))for q,g in X.items()],Y)
        if V:result[l]=V
    return result

class Project:
    def __init__(self,L,K):
        self.R=R=Reduction(L,K)
        self.L=L;self.K=K
        self.bp=b**(K+1)
        self.x,self.y=R.x,R.y
        self.n=L.n
        self.show=False
        self.shift=lru_cache(None)(self.shift)
        self.block=lru_cache(None)(self.block)
    def shift(self,i,n,l):
        # The output modes after inversion of n+1+bM, and recurrence coefficients
        L,R=self.L,self.R
        W=L.right if n>=0 else L.M[i]
        m=n+1
        D=Mat(1,L.n);D[0,l]=1
        q=Q(1,m)
        out=defaultdict(dict)
        for a in range(1,self.K+1):
            D=D*q
            for j,z in enumerate(D.tolist()[0]):
                if z:out[j][(0,)*7+(a,)]=z
            D=-(D*W)
            if iszero(D):break
        return {j:C.from_dict(r)for j,r in out.items()}
    def block(self,i,n):
        L,R=self.L,self.R
        m=n+1
        ends={}
        if i:
            assert n<-1
            c,v=power(R.delta[0,i],m)
            acc(ends,(v,0),R.H0*(-c))
        elif n<0:
            for (v,a),P in R.ends(False,-m,0).items():acc(ends,(v,a),-P)
        else:
            for (v,a),P in R.ends(True,m,0).items():acc(ends,(v,a),P)
        mons={}
        for j in range(R.s):
            if i==j or iszero(L.M[j]):continue
            d=[0]*R.s;d[i]=m;d[j]-=1
            for a,u,(c,r)in R.frac(tuple(d)):
                if (a,u)==(i,n):continue
                acc(mons,(a,u,r),-c*L.M[j])
        return ends,mons
    def push(self,T):
        L=self.L;R=self.R
        tasks=defaultdict(lambda:defaultdict(list))
        output=defaultdict(list)
        t0=time.monotonic()
        for l,(p,v)in T.items():
            W=defaultdict(dict)
            for f,z in v.terms():
                k=int(f[L.j]);u=list(f);u[L.j]=0
                W[k][tuple(u)]=z
            for k,terms in W.items():
                u=C.from_dict(terms);d=list(p)
                if k:d[R.x.lookup[L.x0]]+=k
                for i,n,(c,r)in R.split(d):
                    tasks[i,n][l].append((r,u*c))
        if self.show:print('partial',len(tasks),time.monotonic()-t0,flush=True)
        while tasks:
            i,n=max(tasks,key=lambda h:abs(h[1]+1))
            M=tasks.pop((i,n));V=defaultdict(list)
            for l,B in M.items():
                res=rational(B,self.y)
                if not res:continue
                r,u=res
                if n==-1:
                    for j,q in enumerate(R.E[i].tolist()[l]):
                        if q:output[j].append((r,u*q))
                else:
                    for j,q in self.shift(i,n,l).items():
                        v=u*q%self.bp
                        if v:V[j].append((r,v))
            if not V:continue
            ends,mons=self.block(i,n)
            for l,B in V.items():
                res=rational(B,self.y)
                if not res:continue
                r,u=res
                for (v0,k),P in ends.items():
                    if k>self.K:continue
                    for j,c in enumerate(P.tolist()[l]):
                        if c:output[j].append((plus(r,v0),(u*c*b**k)%self.bp))
                for (a,h,r0),P in mons.items():
                    for j,c in enumerate(P.tolist()[l]):
                        if c:tasks[a,h][j].append((plus(r,r0),u*c))
        W={}
        for l,B in output.items():
            res=rational(B,self.y)
            if res:W[l]=res
        return W
    def final(self,T):
        D=self.push(T)
        A=zero(self.K+1,self.R.outdim)
        for l,(p,u)in D.items():
            assert not any(p)
            for h,z in u.terms():
                assert not any(h[:-1])
                A[int(h[-1]),l]=z
        return A
