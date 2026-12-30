"""Charge-labelled CDR tests for FAf before inserting the secondary virtuality."""
import cdrq5 as c
from collections import Counter,defaultdict
from itertools import combinations
from math import prod
from functools import lru_cache
from flint import fmpq_mpoly_ctx
from pathlib import Path
import json
@lru_cache(None)
def raw():
    P=defaultdict(c.new);L=Counter()
    for d,k,i,p in c.blocks():
        if i==1:L|=Counter(d)
    for d,k,i,p in c.blocks():
        if i==1:
            P[k]+=p*prod(c.mass(h)for h in (L-Counter(d)).elements())
    return P,L
U=fmpq_mpoly_ctx.get(tuple('ABCDEFGHIJKLMN')+('t',))
G=U.gens();t=G[-1]
def idx(i,j):return c.PAIRS.index(tuple(sorted((i,j))))
def angular(groups):
    # A rank-one pivot with generic first normal deviations on all cross edges.
    vals=list(G[:10]);parts=list(groups)
    used=set().union(*parts)
    parts.extend((k,)for k in range(5)if k not in used)
    for g in groups:
        for i,j in combinations(g,2):vals[idx(i,j)]*=t*t
    for g,h in combinations(parts,2):
        i0,j0=g[0],h[0]
        for i in g:
            for j in h:
                if (i,j)==(i0,j0):continue
                w=G[idx(i0,j0)]*(G[10+i-1]if i!=i0 else 1)*(G[10+j-1]if j!=j0 else 1)
                if i!=i0 and j!=j0:
                    w+=t*(G[10+i-1]*G[idx(i0,j)]+G[10+j-1]*G[idx(i,j0)])+t*t*G[idx(i,j)]
                else:w+=t*G[idx(i,j)]
                vals[idx(i,j)]=w
    return vals

def power(g,L):
    M=[sum(1<<i for i in p)for p in g]
    return 2*sum(w for i,w in L.items()if any(i&h==i for h in M))
def check(g):
    P,L=raw();den=power(g,L)
    req=den-2*sum(len(w)-1 for w in g)+1
    if g==[(2,3)]:req-=1
    if g==[(2,3,4)]:return
    if req<=0:return
    vals=angular(g)
    inner=[idx(i,j)for v in g for i,j in combinations(v,2)]
    stat=[]
    for k,p in sorted(P.items()):
        q=p.context().from_dict({m:a for m,a in p.terms()if 2*sum(m[i]for i in inner)<req})
        if not q:stat.append(0);continue
        P0=q.compose(*vals)
        stat.append(sum(1 for e,v in P0.terms()if e[-1]<req))
    print(g,den,req,stat,flush=True)
    return dict(groups=g,power=den,required=req,failed=stat)
def groups():
    for n in [2,3]:
        for h in combinations(range(5),n):yield [h]
    for i,j in combinations(c.PAIRS,2):
        if not set(i)&set(j):yield [i,j]
def mixed():
    P,L=raw()
    a,x,k,p,y,d,q,w,v,f=G[:10]
    vals=[a,x,k*x,t*t*p,y,k*y+t*d,t*t*q,t*t*(w-(1+k)*v-t*f),t*t*v,t*t*(k*v+t*f)]
    soft=(3,6,7,8,9)
    order=2*sum(L[m]for m in (12,17,18,20,24,28))-6
    assert order==10
    checks=[]
    for i,r in sorted(P.items()):
        y0=r.context().from_dict({m:b for m,b in r.terms()if 2*sum(m[j]for j in soft)<=order})
        z=y0.compose(*vals)
        bad=sum(1 for m,b in z.terms()if m[-1]<order or (m[-1]==order and m[7]<2))
        checks.append(bad)
    print('soft-collinear',order,checks,flush=True)
    return dict(groups='g soft and Q pair collinear',power=order+6,required=order,failed=checks)
if __name__=='__main__':
    p,L=raw();print('numerator',L,[(k,len(v))for k,v in p.items()],flush=True)
    rows=[s for g in groups()if(s:=check(g))]
    rows.append(mixed())
    assert not any(any(r['failed'])for r in rows)
    file=Path(__file__).resolve().parents[1]/'results/v20na_power.json'
    file.write_text(json.dumps(rows,indent=1)+'\n',encoding='utf8')
