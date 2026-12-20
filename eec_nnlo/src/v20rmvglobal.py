"""All Taylor orders of the 11 bare RV branch. Positive Feynman parameters and their projective flags."""
from v20rmv_k1 import a,C,one,cache,parts,step,solve,fact_all,names
from v20rmv import lanes,results
from v20fan import dd
from itertools import combinations
from collections import Counter,defaultdict
from functools import lru_cache
from flint import fmpq as Q
from pathlib import Path
import numpy as np
import json,sys,time
def geometries():
    G=defaultdict(list)
    for g,i,k,l,E,N,I,*_ in lanes():
        if k*l!=1:continue
        W=tuple(sorted(set(E)&{5,6,7}))
        R=tuple(sorted(set(E)&{11,13,14}))
        for u in range(1<<len(W)):
            B=tuple(x for j,x in enumerate(W)if (u>>j)&1)
            G[N,I,R,B].append((g,i))
    return G
def physical(N,I,R,B,fix=2,piv=None,chosen=0):
    g=iter(a)
    x,y,r=e=[one if i==fix else next(g)for i in range(3)]
    S=x+y+r
    if piv is None:piv=I[0]
    al={i:one if i==piv else next(g)for i in I}
    H=sum(al.values())
    def mass(u):return sum((e[j]for j in range(3)if (u>>j)&1),0*one)
    hard=[mass(u)for u in R]
    hard+=[sum(al[i]*mass(N[j]^N[i])for i in I)for j in range(len(N))if j not in I]
    Z={m:one if m==chosen else next(g)for m in (*B,0)}
    def coefficient(t):
        q=sum((al[i]*al[j]for i,j in combinations(I,2)if (N[i]^N[j])&t==t),0*one)
        return Z.get(t,0)+Z.get(7,0)+Z[0]*q
    P,U,V=map(coefficient,(3,5,6))
    A=x*U+y*V;D=P*A+r*U*V
    if not A or not D:return
    slope=[(x,4),(y,4),(r,1),(S,-8),(H,-2),(Z[0],-1),(A,-3),(D,2)]
    plain=[*hard,*al.values(),*Z.values()]
    conditions=[x,y,r,S,H,Z[0],A,D,*hard]
    axes=[*al.values(),*(v for t,v in Z.items()if t)]
    return dict(slope=slope,plain=plain,conditions=conditions,axes=axes,size=len(I),mass=len(R),
                polys=fact_all([p for p,v in slope]+plain))

@lru_cache(None)
def support(q,n):
    return tuple(sorted(tuple(map(int,p[:n]))for p,v in cache[q].terms()))
def audit(y):
    F=y['polys']
    d=max(max(i for i,t in enumerate(cache[q].degrees())if t)for q in F)+1
    polys=[np.array(support(q,d),dtype=np.int64)for q in F]
    P=[q for q in polys if len(q)>1]
    I=np.eye(len(P),dtype=np.int64)
    M=np.vstack([np.c_[q,np.tile(I[i],(len(q),1))]for i,q in enumerate(P)])
    from flint import fmpz_mat
    defect=M.shape[1]-fmpz_mat(M.tolist()).rank()
    if defect:return None
    v=dd(M)[:,:d]
    v=v[v.any(axis=1)]
    def val(p):
        return np.min(v@np.array([t[:d]for t,w in p.terms()],dtype=np.int64).T,axis=1)
    slope=sum(w*val(p)for p,w in y['slope'])
    b=np.array([val(p)for p in y['conditions']]).T
    c=np.array([val(p)for p in y['axes']]).T
    h=b[:,4].copy()
    z=b[:,5].copy()+2*h
    b[:,4:6]=0
    b[:,6]-=z
    b[:,7]-=2*z
    b[:,8+y['mass']:]-=h[:,None]
    c[:,:y['size']]-=h[:,None]
    c[:,y['size']:]-=z[:,None]
    ok=(b==0).all(axis=1)&(c>=0).all(axis=1)&(c.sum(axis=1)>0)
    return [(t.tolist(),int(g),bool(a))for t,g,a in zip(v,slope,ok)]

def report():
    G=geometries(); counts=Counter();fail=Counter();records=[];bad=[]
    for (N,I,R,B),ids in G.items():
        y=physical(N,I,R,B)
        if y is None:counts['empty']+=1;continue
        counts['live']+=1
        V=audit(y)
        if V is None:
            counts['scaleless']+=1
            continue
        X=[v for v,k,ok in V if not k and not ok]
        for v,k,ok in V:
            if not k and not ok:fail[tuple(v)]+=1
            if not k:counts['zero']+=1
            counts['rays']+=1
        rec=dict(N=N,I=I,R=R,B=B,ids=ids,rays=len(V),zero=[v for v,k,ok in V if not k],bad=X)
        records.append(rec)
        if X:bad.append(rec)
    print('counts',len(G),counts,fail.most_common(15),'bad',len(bad),flush=True)
    for t in bad[:7]:print(t)
    return records
if __name__=='__main__':
    data=report()
    (results/'v20rmvglobal_rays.json').write_text(json.dumps(data,separators=(',',':'))+'\n',encoding='utf8')
