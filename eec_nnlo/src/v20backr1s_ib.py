"""Projective one-loop tensor integration by parts on the mixed t endpoint."""
from v20rfseven_guard import install
if __name__=='__main__':install(870)
from v20backr1s_mix1 import *
from flint import fmpq_mat
from functools import lru_cache
def om(x,i):return x[:i]+x[i+1:]
def shift(a,i,x=1):return a[:i]+(a[i]+x,)+a[i+1:]
def addto(D,T,a=1):
    if a:
        for k,v in T.items():
            D[k]+=a*v
def clean(T):return {k:q for k,q in T.items()if q}
@cache
def canonical(S,H):
    return min((tuple(tuple(S[i][j]for j in p)for i in p),tuple(H[i]for i in p))
               for p in permutations(range(len(H))))
@cache
def matrix(S,H):
    G=fmpq_mat([[*w,h]for w,h in zip(S,H)]+[[*H,0]])
    n=G.nrows()
    if G.det():
        A=G.inv()
        return 0,tuple(tuple(A[i,j]for j in range(n))for i in range(n))
    B,rank=G.rref()
    piv={}
    for i in range(rank):
        j=next(j for j in range(n)if B[i,j]);piv[j]=i
    j=next(j for j in range(n)if j not in piv)
    v=tuple(-B[piv[k],j]if k in piv else Q(int(k==j))for k in range(n))
    return 1,v
def verify(b0=Q(2,17),y0=Q(2,5),r0=Q(7,9),mirror=False):
    @cache
    def calc(S,H,a,t):
        # nu=N-2-b-t
        n=len(S)
        if not n or not any(H)or not any(any(v)for v in S):return {}
        def pin(i,x=a):
            return calc(tuple(om(y,i)for j,y in enumerate(S)if i!=j),om(H,i),om(x,i),t)
        singular,A=matrix(S,H)
        nu=n-2-b0-t
        D=defaultdict(Q)
        if singular:
            if A[-1]:
                for i,w in enumerate(A[:-1]):
                    if w:addto(D,calc(S,H,shift(a,i,-1),t+1)if a[i]else pin(i),
                              -w*(a[i]or 1)/A[-1])
                return clean(D)
            # Tangent to both H and F. Integrate an antiderivative on this fibre.
            if all(x>=0 for x in A)or all(x<=0 for x in A):return {}
            i=next(j for j,q in enumerate(A)if q)
            e=shift(a,i);c=-1/(A[i]*e[i])
            for j,q in enumerate(A[:-1]):
                if q and i!=j:
                    addto(D,calc(S,H,shift(e,j,-1),t)if e[j]else pin(j,e),q*c*(e[j]or 1))
            return clean(D)
        if any(a):
            j=next(j for j,x in enumerate(a)if x)
            e=shift(a,j,-1)
            addto(D,calc(S,H,e,t),A[j][-1])
            for i,w in enumerate(A[j][:-1]):
                if w:addto(D,calc(S,H,shift(e,i,-1),t+1)if e[i]else pin(i,e),w*(e[i]or 1))
            return clean(D)
        if not A[-1][-1]or t>0:
            c=1/(n-1-2*nu)
            if A[-1][-1]:addto(D,calc(S,H,a,t-1),A[-1][-1]*c)
            for i,w in enumerate(A[-1][:-1]):
                if w:addto(D,calc(tuple(om(y,i)for j,y in enumerate(S)if i!=j),om(H,i),om(a,i),t-1),w*c)
            return clean(D)
        if t<0:
            c=1/A[-1][-1]
            addto(D,calc(S,H,a,t+1),(n+1-2*nu)*c)
            for i,w in enumerate(A[-1][:-1]):
                if w:addto(D,pin(i),-w*c)
            return clean(D)
        return {(*canonical(S,H),t):Q(1)}
    d=defaultdict(Q)
    for i,q,c,f,M,v,dmax,Y in moments():
        if f!=1:continue
        for y in ((y0,1-y0)if mirror else (y0,)):
            D=1-y;P=1+r0
            values={'D':D,'y':y,'r':r0,'P':P,'1':1}
            n=len(M);L=n-2
            S=[[Q(0)]*n for i0 in range(n)]
            for i0,j0 in combinations(range(n),2):
                s=M[i0]^M[j0]
                if s in val and val[s][0]+v[i0]+v[j0]==1:S[i0][j0]=S[j0][i0]=Q(values[val[s][1]])
            S=tuple(map(tuple,S));H=tuple(1-a for a in v)
            A=Q(1)
            for j0 in range(1,dmax+1):A/=L-j0-b0
            raw=defaultdict(Q)
            for nu,j,r,l,e,z,x in Y:
                raw[tuple(nu)]+=A*y**l*D**e*r0**r*P**z*b0**j*Q(x)
            for a,w in raw.items():
                if not w:continue
                for k,t in calc(S,H,a,0).items():d[c,k]+=w*t
    print('cache',calc.cache_info())
    return clean(d)
def summary():
    for flag in (False,True):
        T=verify(mirror=flag)
        print(flag,len(T),Counter((c,len(S),sum(H),t)for c,(S,H,t)in T))
        for k,x in list(T.items())[:4]:print(k,float(x))
if __name__=='__main__':summary()
