"""Common resolution of ALL RR/RV/UV denominators before trace expansion.
No per-monomial fans. Generator and reference implementation."""
from v4toric import *
from v4moments import files,load
from dataclasses import dataclass
from pathlib import Path
import gzip,hashlib
def angles(n):
    r=n-2
    for order in sectors(r):
        d,x,s,w=chart(n,order)
        # The square of each component difference is a consecutive sum
        # squared. Its support contains the square of every participating gap.
        supp={}
        for e,p in sorted(s.items()):
            I=frozenset(j-r for m,c in p.terms() for j in range(r,d) if m[j]==2)
            if I:supp[e]=I
        for j,(p,a,b) in enumerate(w[-r:]):
            supp['diag',j]=frozenset(k-r for m,c in p.terms() for k in range(r,d) if m[k])
        def rec(left,heights,steps):
            if not left:
                yield order,tuple(steps),tuple(heights.get(e,0) for e in combinations(range(n),2))+tuple(heights["diag",j] for j in range(r))
                return
            union=sorted(set.union(set(),*left.values()))
            for i in union:
                hh=heights.copy()
                for e,g in left.items():
                    if i in g:hh[e]=len(steps)+1
                rem={e:g for e,g in left.items() if i not in g}
                U=sorted(set.union(set(),*rem.values()))
                drop=tuple(j for j in union if j!=i and j not in U)
                yield from rec(rem,hh,steps+[(i,drop)])
        yield from rec(supp,{},[])
def masks_to_type(M):
    t=tuple((a^b).bit_count() for a,b in zip(M,M[1:]))
    return min(t,t[::-1])
def types():
    ret=Counter()
    for k,f in files.items():
        obj=load(f)
        for c,d,M,ts in obj['rows']:
            assert M[0]==0 and all(x&y==x for x,y in zip(M,M[1:]))
            ret[masks_to_type(M)]+=1
        del obj
    return ret
def canon_masks(t):
    a=[0]
    for u in t:a.append(((a[-1]+1)<<u)-1)
    return tuple(a)
def systems(n,hh,t=(),j=0):
    # logarithms of sqrt(v), free scale and remaining ordered gap ratios
    r=n-2;d=r+max(hh)+len(t);M=canon_masks(t)
    S={}
    for k,h in zip(combinations(range(n),2),hh):
        S[k]=tuple([int(i+2 in k) for i in range(r)]+[int(i<h) for i in range(max(hh))]+[0]*len(t))
    # All masses, energies and the nested loop form.
    def edge(m):
        return sorted(v for k,v in S.items() if all((m>>i)&1 for i in k))
    sets=[edge(m) for m in range(1<<n) if m.bit_count()>=3]
    sets.extend(sorted(v for k,v in S.items() if i in k) for i in range(n))
    if t:
        ex=[]
        for a,b in combinations(range(len(M)),2):
            for row in edge(M[a]^M[b]):
                u=list(row)
                for k in (a,b):
                    if k!=j:u[d-len(t)+k-int(k>j)]+=1
                ex.append(tuple(u))
        assert ex
        sets.append(sorted(set(ex)))
    # Remove terms dominated along the half-lines.
    uq=sorted(set(tuple(s) for s in sets),key=lambda u:(len(u),u))
    return d,r+1,uq
def inventory():
    tab={}
    for n in (4,5):
        groups=Counter(h for o,s,h in angles(n))
        print(n,len(groups),sum(groups.values()),Counter(max(h) for h in groups),flush=True)
        tab[n]=groups
    return tab
def jobs():
    tab=inventory();T=types()
    print('topologies',T,flush=True)
    for n,t in [(5,()),(4,())]+[(4,p) for p in sorted(T)]:
        for h,w in sorted(tab[n].items()):
            for j in range(1+len(t)):
                d,r,s=systems(n,h,t,j)
                tag=str(n)+'_'+''.join(map(str,h))+'_'+(''.join(map(str,t)) if t else '0')+'_'+str(j)
                yield tag,w,d,r,s
def write():
    out=ROOT/'build/v4global.in'
    out.parent.mkdir(exist_ok=True)
    with out.open('w') as f:
        for name,w,d,r,s in jobs():
            print(name,w,d,r,len(s),file=f)
            for u in s:print(len(u),*(a for row in u for a in row),file=f)
if __name__=='__main__':write()
