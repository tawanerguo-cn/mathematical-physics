"""Exact reduction under permutations of the all-pairs RR integral.
Use blocks(True) with detectors (0,1), or blocks(False) with all ten pairs.
Weights include all diagram factors and epsilon powers separately, not N5.
"""
from v8trace import C,Q,rrblocks,edges,permutations,root,json,gzip,lru_cache,defaultdict,Counter
from flint import fmpq_mat
from math import prod
from time import monotonic
from pathlib import Path
G=C.gens()
zero=lambda:C.constant(0)
def maps():
    for p in permutations(range(5)):
        yield tuple(sum(1<<p[i]for i in range(5)if m>>i&1)for m in range(32)),tuple(G[edges.index(tuple(sorted((p[i],p[j]))))] for i,j in edges)
maps5=tuple(maps())
maps23=tuple(m for m in maps5 if m[0][3]==3)
def den(e,f):
    return tuple(sorted(f[i]for i in e))
@lru_cache(None)
def canonical(e,measured=False):
    return min(((den(e,f),j)for j,(f,g)in enumerate(maps23 if measured else maps5)))
@lru_cache(None)
def stabilizer(e,measured=False):
    return [g for f,g in (maps23 if measured else maps5)if den(e,f)==e]
def avg(e,p,measured=False):
    maps=stabilizer(e,measured)
    return sum((p.compose(*g) for g in maps),zero())/len(maps) if len(maps)>1 else p
mass={m:sum((v for v,(i,j)in zip(G,edges)if m>>i&1 and m>>j&1),zero())for m in range(32)}
def gather():
    table=defaultdict(zero)
    counts={}
    for src in ('RRg','RRi','RRq','RRs'):
        n=N=0
        for c,w,e,P in rrblocks(src):
            if not P:continue
            n+=1;N+=len(P)
            e,j=canonical(tuple(sorted(e)))
            p=P.compose(*maps5[j][1])
            for k,v in enumerate(w.coeffs()):
                if v:table[c,k,e]+=p*v
        counts[src]=n,N
        print(src,n,N,flush=True)
    return {key:p for key,p in table.items()if p},counts
@lru_cache(None)
def basis(e):
    masks=sorted(set(e))
    rows=[[int(m>>i&1 and m>>j&1) for i,j in edges]+[int(m==l)for l in masks]for m in masks]
    a=fmpq_mat(rows).rref()[0]
    R=[]
    for i in range(len(masks)):
        v=sum((g*a[i,j]for j,g in enumerate(G)),zero())
        h=[a[i,j+10]for j in range(len(masks))]
        assert v==sum((mass[m]*x for m,x in zip(masks,h)),zero())
        if not v:raise ArithmeticError('dependent masks',e)
        R.append((v,h))
    return masks,R
def divide(P,e):
    masks,R=basis(e)
    d=defaultdict(zero);p=P
    for v,h in R:
        q,p=divmod(p,v)
        if q:
            for m,x in zip(masks,h):
                if x:d[m]+=x*q
    assert P==p+sum((mass[m]*q for m,q in d.items()),zero())
    return p,d
def reduce_table(raw):
    tab=defaultdict(zero,raw)
    out={}
    for n in range(6,1,-1):
        for c,k,e in sorted(key for key in tab if len(key[2])==n):
            p=avg(e,tab.pop((c,k,e)))
            if not p:continue
            R,d=divide(p,e)
            if R:
                assert R.total_degree()==n-2
                out[c,k,e]=R
            for m,q in d.items():
                if not q:continue
                f=list(e);f.remove(m)
                t,j=canonical(tuple(f))
                tab[c,k,t]+=q.compose(*maps5[j][1])
    assert not tab
    return out
def anchor(tab):
    # Representatives for the ten detector pairs.
    g={m[0].index(3):m for m in maps5}
    assert len(g)==10
    out=defaultdict(zero)
    for (c,k,e),p in tab.items():
        for f,u in g.values():
            a,j=canonical(den(e,f),True)
            out[c,k,a]+=p.compose(*u).compose(*maps23[j][1])
    return {key:p for key,p in out.items()if p}
def stats(tab):
    return dict(shapes=len(set(e for c,k,e in tab)),blocks=len(tab),masks=dict(sorted(Counter(len(e) for c,k,e in tab).items())),terms=sum(map(len,tab.values())),color=dict(Counter(c for c,k,e in tab)))
archive=root/'results/v16group.json.gz'
def base_blocks():
    with gzip.open(archive,'rt')as f:
        for line in f:
            c,k,e,P=json.loads(line)
            if P:yield c,k,tuple(e),C.from_dict({tuple(map(int,m)):Q(q)for m,q in P})
def blocks(measured=True):
    if not measured:yield from base_blocks()
    else:
        tab=anchor({(c,k,e):P for c,k,e,P in base_blocks()})
        for (c,k,e),P in sorted(tab.items()):yield c,k,e,P
def save(tab):
    with archive.open('wb')as fp,gzip.GzipFile('',mode='wb',fileobj=fp,mtime=0)as f:
        for (c,k,e),p in sorted(tab.items()):
            P=[[''.join(map(str,m)),str(q)] for m,q in p.terms()]
            f.write((json.dumps([c,k,e,P],separators=(',',':'))+'\n').encode())
def run():
    t=monotonic()
    tab,counts=gather()
    print('gathered',stats(tab),monotonic()-t,flush=True)
    d={}
    for c,k,e in tab:
        try:basis(e)
        except ArithmeticError:d[e]=1
    print('dependent',len(d),list(d)[:10],flush=True)
    out=reduce_table(tab)
    print('reduced',stats(out),monotonic()-t,flush=True)
    save(out)
    det=anchor(out)
    print('anchor',stats(det),monotonic()-t,flush=True)
    assert {(c,k,e):p for c,k,e,p in blocks(False)}==out
    return dict(input=counts,gathered=stats(tab),reduced=stats(out),measured=stats(det))
if __name__=='__main__':
    (root/'results/v16group.json').write_text(json.dumps(run(),indent=1)+'\n')
