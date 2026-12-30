"""Collinear Feynman-parameter regions of the original RV traces."""
from v20input import *
from v19rv import components
from collections import Counter,defaultdict
from functools import lru_cache
from itertools import combinations
from math import prod
import sys
cov=lambda m,h:(m>>h)&1
def valid(M,h):
    for side in (0,1):
        B=tuple(j for j,x in enumerate(M) if cov(x,h)==side)
        if len(B)>1 and (M[B[0]]^M[B[-1]]).bit_count()>=2:
            yield B
def power_count(src):
    out=Counter();rows=load(files[src])['rows']
    for i,(c,e,M,T) in enumerate(rows):
        hard={h:list(valid(M,h))for h in range(4)}
        if not any(hard.values()):continue
        levels=[set()for _ in range(4)]
        for t in T:
            p=t[3] if len(t)==4 else t[3:]
            uu=p[6]
            b0,b1,b2,b3=p[7:]
            l0,l1,l2,l3=p[0]+p[1]+p[2],p[0]+p[3]+p[4],p[1]+p[3]+p[5],p[2]+p[4]+p[5]
            for h,(l,b) in enumerate(zip((l0,l1,l2,l3),(b0,b1,b2,b3))):
                levels[h].add((l+b,uu+sum(p[7:])-b))
        for h,regions in hard.items():
            for B in regions:
                R=int(bool(cov(M[B[0]],h)))
                deg=max(x+R*y for x,y in levels[h]) -sum(cov(m,h)for m in e)-(len(M)-len(B))-1
                out[c,len(B),len(M)-len(B),R,deg]+=1
    return out
if __name__=='__main__':
    for src in files:
        t0=time.time()
        D=power_count(src)
        for c in colors:
            x=Counter()
            for (col,n,k,R,d),v in D.items():
                if c==col:x[k,R,d]+=v
            if x:print(c,dict(sorted(x.items())),flush=True)
        print(src,time.time()-t0,flush=True)

