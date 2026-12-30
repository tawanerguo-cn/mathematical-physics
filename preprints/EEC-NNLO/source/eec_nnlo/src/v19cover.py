import v18physical as ph
from v11colface import *
from itertools import permutations,combinations
from collections import Counter
import numpy as np
def classify():
 out=Counter(); axes=set()
 for L,V,G,M in ph.atlas:
    for r in V:
        v=ph.shapes(tuple(L))[0]@r
        for p in permutations(range(5),4):
            w=tuple(v[ph.edges.index(tuple(sorted((p[i],p[j]))))]for i,j in pairs)
            if min(w)>0:continue
            a=tuple(([0,0]+r)[i]for i in p)
            d=tuple(b-a[i]-a[j]for b,(i,j)in zip(w,pairs))
            axes.add((a,d,w))
    for row in G:
        live=[i for i in row if M[i] in (0,1,3,4,7)]
        for k0 in range(1,len(live)+1):
            for S in combinations(live,k0):
                r=np.sum([V[i]for i in S],0)
                if not ph.live(((0,0)+tuple(r[:3]),tuple(ph.shapes(tuple(L))[0]@r))):continue
                a=sum(i>0 for i in r[:3]);g=tuple(sorted(M[i]for i in S))
                if a==2:assert 7 in g
                if a==1:assert 3 in g or 4 in g
                if a==0:assert len(S)<=2
                out[a,g]+=1
 return sorted(axes),out
def audit():
 axes,out=classify()
 rows={}
 for k,r in read().items():
    p,E=compressed(r)
    X=np.array([m[:6]for m,w in p.terms()])
    tests=[]
    for a,d,w in axes:
        clusters={frozenset([i]+[j for j in range(4)if i!=j and d[edge(i,j)]])for i in range(4)}
        z=2*sum(a)+4-len(clusters)
        y=sum(min(w[j]for j,(i,l)in enumerate(pairs)if m>>i&m>>l&1) for m in E)
        n=min(X@w)
        if n<y-z:
            assert (sum(a),sum(d),y-z-n)==(0,1,1)
            ij=pairs[d.index(1)]
            assert E.count(sum(1<<j for j in ij))==2
            take(p,E,*ij) # checks both vanishing coefficients before averaging
            tests.append(ij)
    rows[k]=tests
 return dict(axes=len(axes),jet=rows,faces={str((int(i),j)):v for (i,j),v in sorted(out.items())})
if __name__=='__main__':
 data=audit()
 print(data)
 (root/'results/v19cover.json').write_text(json.dumps(data,indent=1)+'\n')
