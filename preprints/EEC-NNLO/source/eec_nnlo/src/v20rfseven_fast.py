"""Cache a ray split by active powers and pack the spectator powers.
Only the integer support is packed. All coefficients remain rational."""
from v20rayform import Reduction,Mat,Q,power
from v20raypush import jump
from v20jseven_forward import fast as generic
from v20jseven_run import Solver
from collections import defaultdict
from functools import lru_cache
import time

def add(D,k,t):
    if not t:return
    if k in D:D[k]+=t
    else:D[k]=t
def scale(t,q):return t if q==1 else -t if q==-1 else t*q

class Packed:
    def __init__(self,L,N):
        self.R=R=Reduction(L,N-1)
        self.L=L
        self.step=tuple(1<<(16*i)for i in range(R.y.n))
        self.held=[(j,self.step[k])for j,k in R.hold]
        self.offset=sum(self.step)*32768
        self.parts=lru_cache(None)(self._parts)
    def pack(self,e):return sum(s*t for s,t in zip(self.step,e)if t)
    def unpack(self,n):
        e=tuple(k-32768 for k in memoryview((n+self.offset).to_bytes(2*len(self.step),'little')).cast('H'))
        assert max(map(abs,e),default=0)<1000
        return e
    def _parts(self,d):
        R=self.R
        q=Q(1);k=0
        for i,x in enumerate(d):
            if not x:continue
            t,h=R.powers[i]
            q*=t**x;k+=x*self.pack(h)
        return [(i,n,c*q,self.pack(g)+k)for i,n,(c,g)in R.frac(d)]
    def split(self,U):
        R=self.R
        D=defaultdict(dict)
        for e,m in U.items():
            v=sum(e[j]*f for j,f in self.held if e[j])
            d=tuple(0 if j is None else e[j]for j in R.act)
            for i,n,c,p in self.parts(d):add(D[i,n],v+p,scale(m,c))
        return D
    def forward(self,U,show=False):
        L=self.L;R=self.R
        nmax=next(iter(U.values())).nrows()
        T=self.split(U)
        V={};end=[{},{}];W=defaultdict(dict)
        J=jump(1,nmax)
        if show:print('packed split',L.n,len(U),sum(map(len,T.values())),flush=True)
        def solve(G,k,M):
            if not G:return G
            G=scale(G,Q(1,k))
            if not M:return G
            q=Q(-1,k);t=G
            for _ in range(1,nmax):
                t=J*t
                if not t:break
                t=scale(t*M,q)
                if not t:break
                G=G+t
            return G
        while T:
            i,n=max(T,key=lambda x:abs(x[1]+1));U=T.pop((i,n))
            if n==-1:
                Z=R.E[i]
                for p,y in U.items():
                    if y:add(V,p,y*Z)
                continue
            m=n+1
            if i:
                assert n<-1
                w,f=power(R.delta[0,i],m)
                da=self.pack(f)
            move=[]
            for j,M in enumerate(L.M):
                if j==i or not M:continue
                d=[0]*L.s;d[i]=m;d[j]=-1
                P=[]
                for a,k,(c,r)in R.frac(tuple(d)):
                    if (a,k)==(i,n):
                        assert n>=0 and c==1 and not any(r)
                        continue
                    P.append((T[a,k],-c,self.pack(r)))
                if P:move.append((M,P))
            S=L.right if n>=0 else L.M[i]
            for p,t in U.items():
                if not t:continue
                y=solve(J*t,m,S)
                if not y:continue
                if i:add(end[0],p+da,scale(y,-w))
                elif n<0:add(W[0,-m,0],p,-y)
                else:add(W[1,m,0],p,y)
                for M,B in move:
                    z=y*M
                    if z:
                        for G,c,f in B:add(G,p+f,scale(z,c))
        while W:
            e,d,r=max(W,key=lambda a:(a[1],-a[2]))
            terms=W.pop((e,d,r))
            if r>=(L.r1 if e else L.r0)or r>=nmax:continue
            X=-L.right if e else L.left
            moves=[]
            if d:
                for j in range(1,L.s):
                    if not L.M[j]:continue
                    Y=[]
                    for k in range(1,d+1):
                        c,t=power(R.delta[j,0],k if e else -k)
                        Y.append((W[e,d-k,r],self.pack(t),-c))
                    moves.append((L.M[j],Y))
            for p,y in terms.items():
                if not y:continue
                if not d:
                    for _ in range(r):y=J*y*X
                    add(end[e],p,y)
                    continue
                g=solve(y,d,-X)
                add(W[e,d,r+1],p,-g)
                for B,B0 in moves:
                    z=(J*g)*B
                    if z:
                        for G,k,c in B0:add(G,p+k,scale(z,c))
        for e,M in enumerate((R.H0,R.H1)):
            if M:
                for p,y in end[e].items():
                    if y:add(V,p,y*M)
        R.frac.cache_clear()
        self.parts.cache_clear()
        return {self.unpack(p):w for p,w in V.items()if w}
def fast(A,L,report=False,combine=True):
    if len(L.order)<=3 or not A or len(A)<40:return generic(A,L,report,combine)
    return Packed(L,next(iter(A.values())).nrows()).forward(A,report)

def activate():
    import v20jseven_forward
    v20jseven_forward.fast=fast

