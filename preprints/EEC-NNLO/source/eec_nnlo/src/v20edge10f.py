"""Mixed 13 mass, J10 Euler reduction. Chain p=(3,4) after combining the two mass weights."""
import gc
import json
import time
from collections import defaultdict

from v20cycleeuler import keys, partition
from v20jthirteen import (FractionChart, audit0, Stage, Set, mzv, ctx, vectors,
                          normalise, results, fast)
from v20tree import plus, ring, add, Rat
from v20jetdbl_general_prepare import terminal
from v20jetdbl_general import close
from v20jetF13_pack import compress
from v20jetF13_six import expand_support

K1=((13,15,15),(3,4),(10,))
K2=((13,13,15),(3,4),(10,))
ORDER=(11,2,0,10,4,3)


def inputs(c):
    ctx.cap=max(ctx.cap,16)
    G,H=partition(keys[1],c)
    data=H[K1]
    assert data==H[K2]
    R=FractionChart(*K1)
    T=R.expression(c,data)
    coeff,alpha=R.K.product([(R.alpha,1)])
    assert coeff==1
    D,A=R.lean({plus(k,alpha):v for k,v in T.items()})
    return D,A,dict(c=c,count_per_mass=len(data),G=list(map(str,G.coeffs())))


def chart(D,A):
    # y_old=1. x,r,s,u are all divided by 1+e after the leaf transfer.
    S=ring()
    g=list(S.gens())
    h=1+g[10]
    g[1]=S.constant(1)
    for j in (0,2,3,4):
        g[j]=g[j]*h
    def change(f):
        out=S.constant(0)
        for m,c in f:
            p=S.constant(c)
            for a,t in zip(g,m):
                if t:p*=a**t
            out+=p
        return out
    M=Set(D)
    factors=[change(f)for f in M.keys]
    E={}
    for f,q in zip(M.keys,factors):
        add(E,q,D[f])
    B=Set(E)
    ch=[B.product([(q,1)])for q in factors]
    assert all(c==1 for c,k in ch)
    jac=B.product([(h,4)])[1]
    T=defaultdict(Rat)
    for k,v in A.items():
        m=list(jac)
        for n,(_,d)in zip(k,ch):
            if n:
                for j,a in enumerate(d):
                    if a:m[j]+=a*n
        T[tuple(m)]+=v
    return E,{k:w for k,w in T.items()if w}


def solve(c=0,order=ORDER,show=False,rescale=True,source=inputs):
    t=time.perf_counter()
    D,T,meta=source(c)
    if 'original_audit' not in meta:
        meta['original_audit']=audit0(D,T,(2,11,0,4,10,1) if source==inputs else order)
    if rescale:
        D,T=chart(D,T)
    meta.update(order=order,audit=audit0(D,T,order),stages=[])
    assert all(v.prec>8 for v in T.values())
    A=vectors(T,8)
    Z=mzv(8)
    C=Z.base
    for i,j in enumerate(order):
        L=Stage(D,order[i:])
        k=Set(D).lookup.get(L.x0)
        drop=k is None or all(u[k]>=0 for u in A)
        meta['stages'].append(dict(j=j,n=L.n,s=L.s,support=len(A)))
        if show:print('stage',c,j,L.n,L.s,L.r0,L.r1,len(A),drop,round(time.perf_counter()-t,2),flush=True)
        if i==len(order)-1:break
        D,C=L.advance(C,Z,drop)
        if i>=2:
            A=compress(expand_support(A,L),L,False)
            meta['stages'][-1]['packed']=len(A)
            if show:print('packed',len(A),round(time.perf_counter()-t,2),flush=True)
        if len(A)*L.n>120000:raise OverflowError(i)
        A=fast(A,L,False)
    h=terminal(A,L,show)
    report={}
    Y=normalise(close(L,C,Z,h,show=show,check=True,details=report),len(order))
    assert not Y[-7] and not Y[-6]
    meta.update(terminal=report,b={str(i):str(Y[i]) for i in range(-5,2)})
    return meta


def run(colors=(0,1,2)):
    path=results/'v20edge10f.json'
    doc=dict(source=keys[1],targets=[K1,K2],combined='1+u',divided_by_G=False,colors={})
    if path.exists():doc=json.loads(path.read_text(encoding='utf8'))
    for c in colors:
        data=solve(c,show=True)
        doc['colors'][str(c)]=data
        path.write_text(json.dumps(doc,indent=2)+'\n',encoding='utf8')
        print('done',c,data['b']['-2'],flush=True)
        gc.collect()


if __name__=='__main__':
    import sys
    run(tuple(map(int,sys.argv[1:])) or (0,1,2))
