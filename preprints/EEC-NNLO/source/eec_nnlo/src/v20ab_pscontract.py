"""Toric polynomial contraction in four variables. Use compressed leading slices."""
import numpy as np
from v20ab_psorders import tables,charts,ROOT,det
from math import prod
import time,json
def matpoly(rec,bits,M,eta):
    d=np.array(rec['odds'],dtype=np.int32)
    I=rec['exps']
    b=np.asarray(bits,dtype=np.int32)
    E=(M*(1-2*b))@I+((M*b)@d)[:,None]
    lo=E.min(1)
    E-=lo[:,None]
    shp=E.max(1)+1
    p=np.argsort(-shp)
    A,B,C,D=map(int,shp[p])
    n=len(eta[p[0]])
    y=rec['coef']
    if A*B*C*D<2600000:
        V=np.zeros((A,B,C,D))
        V[tuple(E[p])]=y
        start=0
    else:
        # Collapse the union of equal trailing triples. This is an exact
        # combinatorial compression, with no low-rank approximation.
        e=((E[p[1]]*C+E[p[2]])*D+E[p[3]])
        m=np.zeros(B*C*D,dtype=bool);m[e]=True
        sel=np.flatnonzero(m)
        inv=np.cumsum(m,dtype=np.int32)-1
        V=np.zeros((A,len(sel)))
        V[E[p[0]],inv[e]]=y
        t=eta[p[0]][:,None]**np.arange(A)[None,:]@V
        V=np.zeros((B*C*D,n))
        V[sel]=t.T
        V=V.reshape(B,C,D,n)
        start=1
    for k in p[start:]:
        a=eta[k][:,None]**np.arange(shp[k])[None,:]
        t=a@V.reshape(shp[k],-1)
        V=np.ascontiguousarray(t.reshape((len(eta[k]),)+V.shape[1:]).transpose(1,2,3,0))
    val=V.transpose(np.argsort(p))
    for k,e in enumerate(lo):
        if e:
            val*=eta[k].reshape(tuple(len(eta[k]) if i==k else 1 for i in range(4)))**e
    return val

def contracted(b,e,eta,z=None):
    M=np.asarray(e['M'],dtype=np.int32)
    if z is None:tab=tables()
    else:
        from v20ab_odds import tables as angled
        tab=angled(z)
    for k,rec in tab.items():
        yield k,matpoly(rec,b,M,eta),rec

def bench(n):
    stk=list(charts())
    a=np.linspace(.01,.99,n);eta=[a]*4
    t0=time.time()
    for idx in (0,32,75,78,128):
        b,e=stk[idx]
        s=time.time()
        for k,p,rec in contracted(b,e,eta):pass
        print(idx,round(time.time()-s,3),e['M'],flush=True)
    print('total',time.time()-t0)
if __name__=='__main__':bench(12)
