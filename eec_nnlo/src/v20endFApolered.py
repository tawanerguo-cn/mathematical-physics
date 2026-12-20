"""Factorized push of the first four harmonic rays."""
from v20endFApoleang import *
from v20endFAred import fast,Reduction,Set,Mat
from time import perf_counter
from flint import fmpq_mpoly_ctx as Ring
import json
K=Ring.get(('y','t','b'))
y0,t0,b0=K.gens()
C0=K.constant(0)
C1=K.constant(1)
def atoms(keys):
    z=[C0]*12
    z[1]=y0
    z[4]=t0
    return tuple(pp(k).compose(*z) for k in keys)
def systems(case,ext):
    Z=MZV(8)
    S=sides(case,Z,ext)
    keys=tuple(sorted(set(S[0][1])|set(S[1][1])))
    return Z,S,keys
def split(case,idx,R,S):
    F=alphabet(case)
    left,right=S[0][0],S[1][0]
    first,second=Set(left[0].D),Set(right[0].D)
    data=defaultdict(dict)
    for (g,k),v in R.items():
        u=[0]*first.n
        w=[0]*second.n
        for f,e in zip(F,k):
            if not e:continue
            j=fkey(f)
            if j in first.lookup:u[first.lookup[j]]+=e
            else:w[second.lookup[j]]+=e
        X=data[tuple(w)]
        a=tuple(u)
        if a not in X:X[a]=Mat(cap,2)
        assert v.prec>=cap
        for i,c in enumerate(v.coeffs()[:cap]):
            if c:X[a][i,g]+=c
    return data

def poly(W,D,keys):
    # Common denominator followed by exact polynomial cancellation in y,t.
    f=Set(D)
    index=[f.lookup.get(k)for k in keys]
    A=atoms(keys)
    ix=keys.index(fkey(ring().gen(1)))
    it=keys.index(fkey(ring().gen(4)))
    T=defaultdict(dict)
    for k,M in W.items():
        e=tuple(0 if j is None else k[j] for j in index)
        for n,row in enumerate(M.tolist()):
            for j,c in enumerate(row):
                if c:T[j].setdefault(e,{})[(0,0,n)]=c
    @lru_cache(None)
    def den(p):
        return prod((a**i for a,i in zip(A,p)if i),start=C1)
    out={}
    for j,R in T.items():
        base=tuple(min(q)for q in zip(*R))
        P=sum((den(tuple(k-a for k,a in zip(e,base)))*K.from_dict(r)for e,r in R.items()),C0)
        if P:out[j]=reducep(P,base,A)
    return out
def reducep(P,base,A):
    d=list(base)
    for i,a in enumerate(A):
        while d[i]<0:
            q,r=divmod(P,a)
            if r:break
            d[i]+=1
            P=q
    return tuple(d),P
def trunc(P):
    return P if P.degrees()[2]<cap else P.context().from_dict({tuple(m):v for m,v in P.terms()if m[2]<cap})

def compact(W,L):
    # Coalesce powers of the passive rays before eliminating the next variable.
    R=Ring.get(('y','t','v','b'))
    fs=Set(L.D)
    markers=[R.constant(0)]*12
    idx=(1,4,L.j)
    for k,j in enumerate(idx):markers[j]=R.gen(k)
    loc=[fs.lookup[fkey(ring().gen(i))]for i in idx]
    A=tuple(pp(k).compose(*markers)for k in fs.keys)
    T=defaultdict(dict)
    for k,M in W.items():
        for h,row in enumerate(M.tolist()):
            for j,c in enumerate(row):
                if c:T[j].setdefault(k,{})[(0,0,0,h)]=c
    @lru_cache(None)
    def den(p):
        return prod((a**n for a,n in zip(A,p)if n),start=R.constant(1))
    out={}
    for j,X in T.items():
        base=tuple(min(p)for p in zip(*X))
        P=sum((den(tuple(i-k for i,k in zip(e,base)))*R.from_dict(c)for e,c in X.items()),R.constant(0))
        if not P:continue
        d,P=reducep(P,base,A)
        for m,c in P.terms():
            k=list(d)
            for i,r in zip(loc,m):k[i]+=int(r)
            k=tuple(k)
            if k not in out:out[k]=Mat(cap,L.n)
            out[k][int(m[3]),j]=c
    return out

def both(W,st):
    M=fast(W,st[0])
    if len(M)>80 and st[1].j==2:M=compact(M,st[1])
    return fast(M,st[1])

def combine(T,keys):
    A=atoms(keys)
    @lru_cache(None)
    def den(p):
        return prod((a**i for a,i in zip(A,p)if i),start=C1)
    out={}
    for j,V in T.items():
        base=tuple(min(q)for q in zip(*(k for k,P in V)))
        P=sum((den(tuple(k-a for k,a in zip(e,base)))*r for e,r in V),C0)
        if P:out[j]=reducep(P,base,A)
    return out

def reduce4(idx,case,color=4,show=False):
    start=perf_counter()
    Z,S,keys=systems(case,idx==62)
    left,right=S[0][0],S[1][0]
    R=raw(idx,color,case)
    T=split(case,idx,R,S)
    Q0=Mat(cap,1)
    Q0[0,0]=1
    V=defaultdict(list)
    size=S[1][2].nrows()
    print('initial',idx,case,len(T),[C.nrows()for L,D,C in S],flush=True)
    for i,(key,X)in enumerate(T.items()):
        W={key:Q0}
        W=both(W,right)
        B=poly(W,S[1][1],keys)
        X=both(X,left)
        A=poly(X,S[0][1],keys)
        if show:print('block',i,len(X),len(W),len(A),len(B),round(perf_counter()-start,2),flush=True)
        for j,(u,p)in A.items():
            for k,(v,q)in B.items():
                g=trunc(p*q)
                if g:V[j*size+k].append((tuple(m+n for m,n in zip(u,v)),g))
    H=combine(V,keys)
    print('coalesced',idx,case,len(H),sum(len(P)for u,P in H.values()),
          min(int(m[2]) for d,P in H.values()for m in P.monoms()),round(perf_counter()-start,2),flush=True)
    out=dict(index=idx,case=case,color=color,keys=[str(pp(k))for k in keys],
             rows=[[j,d,[[list(map(int,m)),str(c)]for m,c in P.terms()]]for j,(d,P)in H.items()])
    (results/f'v20endFApole_{idx}_{case}_{color}.json').write_text(json.dumps(out,separators=(',',':'))+'\n',encoding='utf8')
    return H
if __name__=='__main__':
    import sys
    for idx in map(int,sys.argv[1:]):
        for case in range(2):reduce4(idx,case,show=True)
