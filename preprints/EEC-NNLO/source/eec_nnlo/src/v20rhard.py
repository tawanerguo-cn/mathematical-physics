"""Ordinary x^n region of the fixed-angle RR kernel.
Positive detector and spectator masses are scaled by R. The angular source
derivatives have the same homogeneity as the original propagator variables.
"""
from v20treecalc import *
from v20last import close
from functools import lru_cache
from itertools import combinations,permutations
from collections import Counter
from pathlib import Path
import csv,json,time
def connected():
    with (results/'v20ledger_index.csv').open(encoding='utf8')as f:
        return {int(r['i']):dict(masks=tuple(map(int,r['masks'].split())),count=int(r['records']))for r in csv.DictReader(f)
                if r['topology']=='connected'and r['owner']=='uncovered'}
def group(e):
    singles=tuple(k for k in sorted(set(e))if (k&28).bit_count()==1)
    shared=tuple(k for k in sorted(set(e))if k>=28)
    pairs=tuple(k for k in sorted(set(e))if (k&28).bit_count()==2)
    return singles,pairs,shared
def compressed(e):
    a,p,b=group(e)
    return p,b,any((k&3)==3 for k in a)
def vset(k):return tuple(j for j in range(2,5)if k>>j&1)
def chart(e,gauge=4,change='R',tri='H',full=False):
    """Drop detector-only singleton masses by exact beta integration.
    One joint variable is used for the shared singleton masks.
    """
    assert 3 not in e
    a,p,b=group(e)
    ids=p+b
    if full:ids+=a
    elif any(k&3==3 for k in a):ids+=(0,)
    n=len(ids)+2
    g=ring().gens()
    o=ring().constant(1);z=ring().constant(0)
    legs=[j for j in range(2,5)if j!=gauge]
    r={gauge:o,legs[0]:g[0],legs[1]:g[1]}
    R=sum(r.values());X=R if change=='R'else o
    s={h:g[2+i]for i,h in enumerate(ids)}
    H=o+sum(s[k]for k in b) if b and tri=='H' else o
    u={k:t if k in b else t*H for k,t in s.items()}
    def uses(i,j,masks=ids):return sum((u[k]for k in masks if k>>i&1 and k>>j&1),z)
    if change=='R':
        def U(i,j):return o+uses(i,j)
        D=sum(r[i]*prod((U(i,j)for j in r if j!=i),start=o)for i in r)
    else:
        assert tri=='none'
        D=o+sum((r[i]+r[j])*uses(i,j)for i,j in combinations(r,2))+R*sum(r[i]*prod((uses(i,j)for j in r if j!=i),start=o)for i in r)
    A,B=[X+sum(r[i]*uses(a,i)for i in r)+u.get(0,z)for a in (0,1)]
    fs=[R,A,B,D,H]
    return dict(keys=ids,legs=legs,active=tuple(range(n)),r=r,factors=fs,polys=getset(fs))
def legal(F,j):
    return all(deg(k)[j]<=1 for k in F)
def fullorder(F,active,positive=True,limit=16,maxroots=6):
    """Search all orders under explicit root/support caps and keep the cheapest."""
    best=None;stats=Counter()
    def rec(S,X,order,layers,cost):
        nonlocal best
        if not X:
            flags0=[]
            for i,P in enumerate(layers):
                f=flags(P,order[i+1:])
                if any(c!=1 for terms in f for j,c in terms):
                    flags0.append((i,list(map(str,[c for q in f for j,c in q]))))
            ok=not flags0
            kind='mzv'if ok else ('euler'if len(flags0)==1 and flags0[0][0]==len(order)-1 and len(layers[-1])==2 and set(flags0[0][1])in ({'1','2'},{'1','1/2'},{'1','-1'}) else 'general')
            item=({'mzv':0,'euler':1,'general':2}[kind],cost,tuple(len(L)for L in layers),order,flags0)
            if best is None or item<best:best=item
            return
        if limit and len(S)>limit:
            stats['size']+=1;return
        if all(not legal(S,j)for j in X):
            stats['nonlinear']+=1;return
        for j in X:
            if not legal(S,j):continue
            V=[k for k in S if deg(k)[j]]
            if maxroots and len(V)>maxroots:stats['roots']+=1;continue
            if not V:stats['flat']+=1;continue
            if positive and len(X)>1 and any(c<0 for k in V for a,c in k):
                stats['sign']+=1;continue
            if best is not None and best[0]==0 and cost*len(V)>best[1]:continue
            P=tuple(split(k,j)for k in V)
            W=tuple(l for l in X if l!=j)
            rec(reduce1(S,j),W,order+(j,),layers+(P,),cost*len(P))
    rec(F,active,(),(),1)
    return best,stats
def stats0():
    t=connected()
    C=Counter(compressed(v['masks'])for v in t.values()if 3 not in v['masks'])
    print(len(t),sum(C.values()),len(C),Counter(len(k[0])+len(k[1])+int(k[2])for k in C))
    for idx in (187,192,344,584,626):
        e=t[idx]['masks'];o=chart(e)
        print(idx,e,o['keys'],[str(pp(f))for f in o['polys']],fullorder(o['polys'],o['active']),flush=True)
if __name__=='__main__':stats0()
