"""Sparse common-denominator arithmetic for X,Y, retaining A=1+a,H=1+h,C=1+a+h*c as variables."""
import v20rvjet_euler as eu
from v20rvjet_euler import *
from functools import lru_cache
from math import prod
import sys
import gc
from v20jric_d import system,weights,gamma_key
from v20jric_seed import initialX
from v20jric_push import stage_path,readstage,stash
from v20input import results
import json

@lru_cache(None)
def rep(i):
    v=pool.gens()
    X,Y,A,d,H,C0,l,z=v
    idx=names.index('h');jdx=names.index('c')
    den=max(0,max(int(p[jdx]-p[idx])for p,n in P[i].terms()))
    u=pool.constant(0)
    for pw,n in P[i].terms():
        px,py,pa,pd,ph,pc,pl=map(int,pw)
        u+=int(n)*X**px*Y**py*(A-1)**pa*d**pd*(H-1)**(ph-pc+den)*(C0-A)**pc*l**pl
    return u,den
@lru_cache(None)
def atom(i,n):
    if i==-1:return (pool.gens()[names.index('h')]-1)**n
    return rep(i)[0]**n
@lru_cache(None)
def lone(i):
    if i==-1 or len(rep(i)[0])!=1:return None
    p,n=next(iter(rep(i)[0].terms()));assert n==1
    return tuple(map(int,p[:-1]))

def summation(G):
    # G is [(powers,polynomial)]; powers only contain composite factors.
    if len(G)==1:return G[0]
    counts=defaultdict(set)
    for p,t in G:
        for i,n in p:counts[i].add(n)
    idx=max(counts,key=lambda i:(len(counts[i]),len(atom(i,1))))
    parts=defaultdict(list)
    for p,t in G:
        d=dict(p)
        j=d.pop(idx,0)
        parts[j].append((tuple(d.items()),t))
    items=[]
    for j,V in parts.items():
        p,t=summation(V)
        if t:items.append((monadd(p,((idx,j),)),t))
    if not items:return (),pool.constant(0)
    if len(items)==1:return items[0]

    common=dict(items[0][0])
    for i in tuple(common):
        common[i]=min(dict(p).get(i,0)for p,t in items)
    common=tuple((i,n)for i,n in common.items()if n)
    z=pool.constant(0)
    for p,t in items:
        for i,n in monadd(p,monscale(common,-1)):t*=atom(i,n)
        z+=t
    return common,z
def fast(T):
    W=defaultdict(list)
    for (p,k),v in T.items():
        if v.length():W[k].append((p,v))
    gens=[ident(q)for q in (X,Y,1+a,d,1+h,1+a+h*c,l)]
    out={}
    for k,t in W.items():
        low=defaultdict(int)
        for p,v in t:
            for i,n in p:low[i]=min(low[i],n)
        mul=tuple((i,-n)for i,n in sorted(low.items())if n)
        vals=[(monadd(p,mul),v)for p,v in t]
        den=lambda p:sum(rep(i)[1]*n for i,n in p)
        m=max(den(p)for p,v in vals)
        group=defaultdict(dict)
        for p,v in vals:
            ex=[0]*len(names)
            rest=[]
            if m>den(p):rest.append((-1,m-den(p)))
            for i,n in p:
                pp=lone(i)
                if pp is None:rest.append((i,n))
                else:
                    for u,z in enumerate(pp):ex[u]+=n*z
            z=group[tuple(rest)]
            e=tuple(ex)
            for i,cf in enumerate(v.coeffs()):
                if cf:z[e+(i,)]=z.get(e+(i,),Q(0))+cf
        q,A=summation([(p,pool.from_dict(w))for p,w in group.items()])
        if not A:continue
        for i,n in q:A*=atom(i,n)
        hden=m
        # Each cancelled denominator reduces the common denominator and
        # removes its accompanying (H-1)^(-den) from the represented numerator.
        for i,n in mul:
            for _ in range(n):
                u,z=divmod(A,atom(i,1))
                if z:break
                A=u;low[i]+=1
                hden-=rep(i)[1]
        while hden>0:
            u,z=divmod(A,atom(-1,1))
            if z:break
            A=u;hden-=1
        low[ident(h)]-=hden

        com=tuple(sorted((i,n)for i,n in low.items()if n))
        w=defaultdict(lambda:[Q(0)]*NQ)
        for pt,v in A.terms():w[tuple(map(int,pt[:-1]))][int(pt[-1])]=v
        for pt,cf in w.items():
            q=monadd(com,tuple((i,n)for i,n in zip(gens,pt)if n))
            addterm(out,(q,k),Series(cf,prec=NQ))
    return {k:v for k,v in out.items()if v.length()}

def generate():
    G,S=initialX()
    W=pack(weights(),1)
    for e in G:
        if stage_path(e.name).exists():
            W=readstage(e);print('loaded',e.name,shape(W),flush=True);continue
        op=Euler(e)
        eu.compress=fast if e.name in 'XY' else compress
        try:W=op.run(W)
        except Exception:
            if hasattr(op,'bad'):print('inactive',len(op.bad),flush=True)
            raise
        print(e.name,shape(W),flush=True)
        stash(e,W)
        op.coeff.cache_clear();op.decompose.cache_clear();op.partial.cache_clear()
        del op;gc.collect()
    print('final letters',sorted(set(str(P[q])for p,k in W for q,n in p if n<0)),flush=True)
    data=dict(axes='XYhc',gamma=gamma_key(),rows=[[[[str(P[i]),n]for i,n in p],k,list(map(str,x.coeffs()))]for (p,k),x in W.items()],
             seed=[list(map(str,v))for v in S])
    (results/'v20jric_p_weight0.json').write_text(json.dumps(data,separators=(',',':'))+'\n',encoding='utf8')
    return G,S,W
if __name__=='__main__':generate()
