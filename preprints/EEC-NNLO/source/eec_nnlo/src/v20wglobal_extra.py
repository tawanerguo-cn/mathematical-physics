"""Supplementary charts for the Gram-reduced six-axis rows."""
from v20wglobal_tail import *
from itertools import product
from v20rfglobal_tree import relevant
from v20rfguard import guard
from functools import lru_cache
from pathlib import Path

def relabel(key,j,k):
    I,p,J=key
    t=lambda a: k if a==j else j if a==k else a
    def mask(m):
        return sum(1<<t(h)for h in range(4)if m>>h&1)
    return (tuple(sorted(map(mask,I))),
            tuple(sorted(ang.index(tuple(sorted(map(t,ang[h]))))for h in p)),
            tuple(sorted(map(mask,J))))

def variants(key):
    for a,b in product(range(2),repeat=2):
        x=key
        if a:x=relabel(x,0,1)
        if b:x=relabel(x,2,3)
        yield x

R=relevant()
@lru_cache(None)
def normal(key):
    U=[t for t in variants(key)if len(t[0])==0 or t[0]in ((7,),(13,))]
    for c in U:
        if any(A==c[0]and q==c[1]and set(c[2])<=set(K)for A,q,K in R):return
    return min(U)

def subkeys(k):
    for n in range(len(k)+1):yield from combinations(k,n)

def extensive():
    T={}
    for i,(I,p,J)in enumerate(R):
        if len(I)+len(p)!=3:continue
        wanted=set()
        for A,q in product(subkeys(I),subkeys(p)):
            h=normal((A,q,J))
            if h:wanted.add(h)
        T[i]=sorted(wanted)
    return T

def choose(k,level):
    if shape(k[1])=='chain':
        w=find(*fraction(k),1)
        if w:return dict(method='fraction',parts=[w])
    for name,K,V,G in extras(k):
        w=find(K,V,G,1)
        if w:return dict(chart=name,**w)
        cleanup()
    w=solve_leaf(k,1)
    if w:return w
    if level:
        for name,K,V,G in sums(k):
            q=find(K,V,(G[0],),1)
            if q:return dict(chart=name,**q)
            cleanup()

def ident(k):
    return '_'.join('.'.join(map(str,h))or'-'for h in k)
path=results/'v20wglobal_extra.json'
def saved():
    return json.loads(path.read_text(encoding='utf8'))if path.exists()else{}
def run(level=0):
    T=extensive()
    allkeys=sorted(set(k for z in T.values()for k in z),key=lambda h:(len(h[2]),len(h[1])+len(h[0]),h))
    plans={}
    print('plan',len(allkeys),flush=True)
    for h in allkeys:
        if ident(h)in plans:continue
        w=choose(h,level)
        print(ident(h),w and w.get('method',w.get('chart')),len(plans),flush=True)
        if w:
            plans[ident(h)]=w
            path.write_text(json.dumps(plans,separators=(',',':'))+'\n',encoding='utf8')
        cleanup()
    print('missing',[i for i,J in T.items()if any(ident(k)not in plans for k in J)])
if __name__=='__main__':
    import sys
    guard(840)
    run(int(sys.argv[1])if len(sys.argv)>1 else 0)
