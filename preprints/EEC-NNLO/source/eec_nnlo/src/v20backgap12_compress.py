"""Rational compression and dual invariant subspace in Gaussian dlog systems."""
from v20backgap12_stage import *
from v20jetr import pp,deg
from v20ray import subspace,join,rows,columns,pivot
from itertools import islice
from collections import Counter,defaultdict
def cancel(tab,K):
    if not tab:return {}
    u=next(iter(tab.values()));m,n=u.nrows(),u.ncols()
    X=ring(); Z=X.constant(0)
    base=tuple(map(min,zip(*tab)))
    mono=[i for i,k in enumerate(K)if len(k)==1]
    ids=[next(j for j,x in enumerate(K[i][0][0]) if x)for i in mono]
    other=[i for i in range(len(K))if i not in mono]
    powers={}
    def p(i,h):
        if (i,h)not in powers:powers[i,h]=pp(K[i])**h
        return powers[i,h]
    groups=defaultdict(list)
    for e,T in tab.items():
        j=tuple(e[i]-base[i]for i in other)
        r=[0]*12
        for a,b in zip(mono,ids):r[b]=e[a]-base[a]
        groups[j].append((tuple(r),T))
    total=defaultdict(lambda:Z)
    for j,L in groups.items():
        w=prod((p(i,h) for i,h in zip(other,j)if h),start=X.constant(1))
        pieces=defaultdict(dict)
        for r,T in L:
            for a,row in enumerate(T.tolist()):
                for b,q in enumerate(row):
                    if q:pieces[a,b][r]=q
        for ab,P in pieces.items():total[ab]+=X.from_dict(P)*w
    out={}
    for (a,b),P in total.items():
        if not P:continue
        exps=list(base)
        for i in other:
            r=pp(K[i])
            while exps[i]<0:
                t,z=divmod(P,r)
                if z:break
                P=t;exps[i]+=1

        for v,q in P.terms():
            u=exps.copy()
            for i,j in zip(mono,ids):u[i]+=int(v[j])
            u=tuple(u)
            if u not in out:out[u]=zero(m,n)
            out[u][a,b]=q
    return out
def push_small(D,T,order,N,verbose=False,keep=2):
    assert keep==2
    Z=mzv(N);C=Z.base
    V={c:vectors(k,N) for c,k in T.items()}
    t0=time.monotonic()
    for i,j in enumerate(order[:-2]):
        L=Stage(D,order[i:])
        idx=Set(D).lookup.get(L.x0)
        omit=idx is None or all(k[idx]>=0 for rows in V.values()for k in rows)
        D,C=L.advance(C,Z,omit)
        if verbose:print(' stage',j,omit,C.nrows(),usage(),flush=True)
        vals={}
        for c,x in V.items():
            if i==0:
                vals[c]=forward(x,L)
                continue
            buckets={}
            iterator=iter(x.items())
            while part:=dict(islice(iterator,650)):
                y=forward(part,L)
                for u,M in y.items():
                    if u in buckets:buckets[u]+=M
                    else:buckets[u]=M
                del y
                if len(buckets)>14000:
                    buckets=cancel(buckets,tuple(sorted(D)))
            y=buckets
            if verbose:print(' raw',c,len(y),round(time.monotonic()-t0,1),usage(),flush=True)
            vals[c]=cancel(y,tuple(sorted(D)));del y
        if i:D,C,V=dual(D,C,vals,verbose,cancel_once=False)
        else:V=vals
    return D,C,V
def inspan(V):
    X=next(next(iter(c.values()))for c in V.values()if c);n=X.ncols()
    R=Mat(0,n)
    it=(M for c,T in V.items()for M in T.values())
    while R.nrows()<n:
        h=list(islice(it,96))
        if not h:break
        T,nr=join(R,*h).rref()
        R=rows(T,range(nr))
    return R
def dual(D,C,V,verbose=False,cancel_once=True):
    K=tuple(sorted(D))
    if cancel_once:V={c:cancel(tab,K) for c,tab in V.items()}
    V={c:tab for c,tab in V.items()if tab}
    R=inspan(V)
    d,_,E=subspace({k:v.transpose()for k,v in D.items()},R.transpose())
    E=E.transpose()
    I=pivot(E,E.nrows())
    if verbose:print('reduce',C.nrows(),R.nrows(),E.nrows(),sum(map(len,V.values())),usage(),flush=True)
    V={c:{p:columns(M,I)for p,M in tab.items()}for c,tab in V.items()}
    keep=[bool(d[k]) or any(e[i] for v in V.values()for e in v)for i,k in enumerate(K)]
    removed=[i for i,t in enumerate(keep)if not t]
    if removed:
        if verbose:print('removed',[pp(K[i])for i in removed],flush=True)
        V={c:{tuple(y for y,h in zip(e,keep)if h):M for e,M in tab.items()}for c,tab in V.items()}
    return {k:d[k].transpose()for k,h in zip(K,keep)if h},E*C,V
