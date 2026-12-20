"""Exact common Newton fan via integer double description."""
from math import gcd
from functools import reduce
from collections import Counter
import json,sys,time
from pathlib import Path
import numpy as np
from flint import fmpz_mat
from v16geom import supp
from v18rv_geom import setup as rv_setup
ROOT=Path(__file__).resolve().parents[1]
def rank_minor(A):
    B=fmpz_mat(A.tolist()).transpose()
    H,den,rank=B.rref()
    assert rank==A.shape[1], (rank,A.shape)
    ids=[];i=0
    for j in range(rank):
        while not H[j,i]:i+=1
        ids.append(i);i+=1
    C=fmpz_mat(A[ids].tolist())
    inv=C.inv();det=abs(C.det());V=[]
    for j in range(rank):
        v=[int(inv[i,j]*det) for i in range(rank)]
        g=reduce(gcd,v)
        V.append([x//g for x in v])
    return ids,np.array(V,dtype=np.int64)
def dd(A,stats=None):
    A=np.asarray(A,dtype=np.int64)
    m,d=A.shape
    ids,V=rank_minor(A)
    used=np.zeros(m,dtype=bool)
    used[ids]=True
    tight=[((1<<d)-1)^(1<<i) for i in range(d)]
    bit=1<<d;size=len(V)
    # Tight sets are enough for adjacency. Redundant inequalities with
    # no negative rays can be omitted since the current cone only shrinks.
    mx=max(1,int(abs(A).max())*d)
    while True:
        assert int(abs(V).max())**2*2*mx < 2**62
        H=A@V.T
        assert H[used].min()>=0
        neg=(H<0).sum(axis=1)
        if not neg.any():break
        pos=(H>0).sum(axis=1)
        j=int(np.argmin(np.where(neg>0,neg*pos*(len(V)+1)+neg,2**60)))
        used[j]=True
        a=H[j];minus=np.where(a<0)[0].tolist()
        plus=np.where(a>0)[0].tolist()
        keep=np.where(a>=0)[0].tolist()
        new=[tight[i] if a[i] else tight[i]|bit for i in keep]
        es=[]
        for i in minus:
            u=tight[i]
            for k in plus:
                w=u&tight[k]
                if w.bit_count()<d-2:continue
                if any(w&t==w and l!=i and l!=k for l,t in enumerate(tight)):continue
                es.append((i,k));new.append(w|bit)
        if not plus:raise ArithmeticError('cone is not full dimensional')
        if not es:  # hyperplane through old rays only
            V=V[keep];tight=new;bit<<=1
            continue
        u,v=np.array(es).T
        W=a[v,None]*V[u]-a[u,None]*V[v]
        W//=np.gcd.reduce(abs(W),axis=1)[:,None]
        V=np.vstack((V[keep],W))
        size=max(size,len(V));tight=new;bit<<=1
    if stats is not None:stats.append((len(V),bit.bit_length()-1,size))
    return V
def supports(P):
    return [np.array(supp(q),dtype=np.int64)for q in P if len(q)>1]
def rays(P,stats=None):
    parts=supports(P)
    s=len(parts);n=parts[0].shape[1]
    eye=np.eye(s,dtype=np.int64)
    A=np.vstack([np.c_[p,np.tile(eye[i],(len(p),1))] for i,p in enumerate(parts)])
    V=dd(A,stats)
    R=[tuple(map(int,r[:n])) for r in V if any(r[:n])]
    assert len(R)==len(set(R)) and all(reduce(gcd,t)==1 for t in R)
    return np.array(sorted(R),dtype=np.int64)
def generate_rv(start=0,stop=None,out=None):
    G=json.loads((ROOT/'results/v18rv_geom.json').read_text(encoding='utf8'))
    nall=len(G) if stop is None else stop
    hist=Counter();t=time.perf_counter()
    stats=[];table=[]
    for i in range(start,nall):
        e,M,L,n,_,_=G[i]
        P,tt,ww=rv_setup((e,M))
        V=rays(P,stats)
        S=set(map(tuple,V.tolist()))
        assert len(V)==n and all(tuple(w)in S for w,l,s in L),(i,len(V),n)
        B=np.stack([np.min(V@np.array(supp(q)).T,axis=1) for q in P],axis=1)
        slope=V[:,0]+2*V[:,1]+B@np.array([-3,-4,1,-2,-2])
        assert all(slope[V.tolist().index(w)]==s for w,l,s in L)
        assert np.sum(slope<0)==1 and np.min(slope)==-2
        table.append([e,M,V.tolist()])
        hist.update(map(int,slope))
        if (i-start+1)%50==0 or i==nall-1:
            print(i,len(V),np.max(stats,axis=0).tolist(),round(time.perf_counter()-t,3),flush=True)
    print('count, rays, slopes',len(table),sum(len(r[2]) for r in table),sorted(hist.items()))
    if out:
        import gzip
        data=json.dumps(table,separators=(',',':')).encode('utf8')
        Path(out).write_bytes(gzip.compress(data,mtime=0))
    return table
if __name__=='__main__':
    if len(sys.argv)>1:
        generate_rv(int(sys.argv[1]),int(sys.argv[2]),*sys.argv[3:])
    else:generate_rv(out=ROOT/'results/v20fans_rv.json.gz')
