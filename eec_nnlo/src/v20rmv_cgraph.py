"""Compatibility graph reduction. All axes are 0 to infinity."""
from v20rmv_merge import *
def pairs(i,j):return (i,j)if i<=j else (j,i)
def complete(F):return frozenset(combinations(F,2))
@lru_cache(30000)
def project(F,links,j):
    carry=set();leaves=[];edges=defaultdict(set)
    def edge(q,s,t):
        for z in factors(q):edges[z].add((s,t))
    for s in F:
        d,b=parts(s,j)
        if d is None:return None
        if b is None:
            edges[s].add((s,'plain'))
        else:
            edge(b,s,'inf')
            edge(d,s,'0')
            for q,c,e in leaves:
                if pairs(q,s)in links:edge(d*e-c*b,s,q)
            leaves.append((s,d,b))
        if len(edges)>34:return None
    def linked(u,v):
        x,y=u;s,t=v
        if y!='plain' and t!='plain' and {x,y}.isdisjoint((s,t)):return False
        return all(pairs(i,k)in links for i in (x,y)for k in (s,t)if i!=k and i not in ('0','inf','plain')and k not in ('0','inf','plain'))
    nxt=tuple(sorted(edges))
    g=frozenset((x,y)for x,y in combinations(nxt,2)if any(linked(u,v)for u in edges[x]for v in edges[y]))
    return nxt,g
@lru_cache(32000)
def graphsolve(F,g):
    if not F:return ''
    rank=[]
    for j in range(len(names)):
        degs=[cache[s].degrees()[j]for s in F]
        if max(degs)==1:rank.append((sum(degs)+(5 if j<2 else 0),j))
    for _,j in sorted(rank):
        T=project(F,g,j)
        if T is not None:
            order=graphsolve(*T)
            if order is not None:return names[j]+order
    return None
def go(group):
    for r in residual():
        E,N=tuple(r['E']),tuple(r['N'])
        if group>=0 and len(E)!=group:continue
        ok=False
        for s in range(2):
            for p in (2,1,0):
                F=chart(E,N,p,s)
                order=graphsolve(F,complete(F))
                if order:ok=True;break
            if ok:break
        print(E,N,p,order,len(cache),flush=True)
if __name__=='__main__':
    import sys
    go(int(sys.argv[1]))
