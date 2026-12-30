"""Combining cycles before transporting the common logarithmic connection."""
from v20rfringnat import *
from v20rhard_compact import shrink
from v20rthree_blocks import lattice
from collections import Counter
def raw(c,ids):
    ctx.cap=15
    Qs=defaultdict(lambda:defaultdict(Poly))
    for idx,t in entries():
        if idx in ids and c==t:
            I,g,sec,W=next(chosen(idx,c))
            assert not sec and I[0]==13
            for m,L in W.items():
                for k,v in reduce_rows(L).items():Qs[I,g,m][k]+=v
    return Qs
def relpair(K,a,b):
    u,v=a[1],b[1]
    assert a[0]==b[0]==1
    pairs=[(abs(u[k])+abs(v[h]),k,h)for k in range(K.n)for h in range(K.n)if abs(u[k]*v[h]-u[h]*v[k])==1]
    if pairs:
        _,k,h=min(pairs)
        return u,v,k,h
def identities(D):
    K=Set(D)
    out=[]
    for i,V in shifts(K.keys):
        rel=relpair(K,*V)
        if rel:out.append(rel)
    x,y,r,s,u,v,t,a,d=ring().gens()[:9]
    F=(1+s)*(1+x)*(1+d);T=1+t;R=1+r
    for M,N in [(F-d,d),(F-d,d*(1+u)),(T,a*R),(1+t,a),(1+s,d*s),(1+s*(1+d),s*a*(1+d))]:
        try:U=K.product([(M,1),(M+N,-1)]);W=K.product([(N,1),(M+N,-1)])
        except KeyError:continue
        rel=relpair(K,U,W)
        if rel and rel not in out:out.append(rel)
    return out
def compress(A,D,show=False):
    T=identities(D)
    for j in range(2):
        start=len(A)
        for rel in T:
            if not A:return {}
            size=len(A);A=lattice(A,rel)
            if show and size>len(A)*1.02:print('lattice',j,rel[2:],size,len(A),mem(),flush=True)
        if len(A)>.9*start:break
    return A
def merged(c,ids=(158,164,172,190,191,194),show=True):
    Qs=raw(c,ids)
    C=defaultdict(Poly)
    T=TCycle((13,15),(13,),1)
    st=monotonic()
    for (I,g,m),H in Qs.items():
        S=TCycle(I,g,m)
        pos=tuple(S.K.lookup.get(k,-1)for k in T.K.keys)
        assert all(T.D[k]==S.D.get(k,zero(1))for k in T.D)
        for (X,d),w in H.items():
            if not w:continue
            A=S.expression([(0,X,d,Q(1),0)])
            for u,v in A.items():
                k=u if g else tuple(u[t]if t>=0 else 0 for t in pos)
                C[k]+=(w*Poly(v.coeffs())).truncate(9)
        if show:print('group',I,g,m,len(H),len(C),mem(),round(monotonic()-st,1),flush=True)
    E={k:v for k,v in C.items()if v}
    del C
    return T,T.D,E
