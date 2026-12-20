"""Independent Newton-fan cross-check for singlet RV. Run python src/srv3_hull.py.

Reconstruct the polynomial supports, then use a numerical 4D convex hull
of their Minkowski sum and a simplex. Check the rounded primitive normals
on the original supports by exact arithmetic. This is a cross-check, while
srv3_fan.py provides completeness by exhaustive integer enumeration.
"""
from itertools import combinations
from pathlib import Path
import json
import numpy as np
from scipy.spatial import ConvexHull
from sympy import Poly,Matrix,symbols

ROOT=Path(__file__).resolve().parents[1]
def supports():
    s=dict(zip(combinations(range(4),2),symbols('s01 s02 s03 s12 s13 s23')))
    total=sum(s.values())
    def x(i):return sum(v for k,v in s.items() if i in k)
    f=[total-x(i) for i in range(4)]
    f.extend(x(i)*x(j)-total*v for (i,j),v in s.items())
    for p,v in s.items():
        other=tuple(sorted(set(range(4))-set(p)))
        if p<other:
            w=s[other]
            f.append((total-v-w)**2-4*v*w)
    assert len(f)==13
    return list(s),[np.array(Poly(z,*s.values()).monoms(),dtype=int) for z in f]

def all_trees():
    subsets=[a for k in (2,3) for a in combinations(range(4),k) if not (0 in a and 1 in a)]
    return sorted((a,b) for a,b in combinations(subsets,2) if not set(a)&set(b) or set(a)<set(b))

def verify_primitive(r,groups):
    # Face of the Minkowski sum with inward normal r: sum of the exposed
    # faces. Affine dimension three means a genuine facet. The simplex
    # contributes exactly the coordinate directions with r_i=0.
    spans=[]
    for g in groups:
        dots=g@r
        exposed=g[dots==min(dots)]
        spans.extend((exposed[1:]-exposed[0]).tolist())
    assert Matrix(spans).rank()==3
    assert min(r)>=0 and np.gcd.reduce(r)==1

def hull(tree,edges,G):
    m=np.array([[int(2 in k),int(3 in k),int(set(k)<=set(tree[0])),int(set(k)<=set(tree[1]))] for k in edges])
    simplex=np.vstack([np.zeros(4,dtype=int),np.eye(4,dtype=int)])
    groups=[simplex]+[g@m for g in G]
    v=groups[0]
    for l in groups[1:]:
        v=np.unique((v[:,None,:]+l[None,:,:]).reshape(-1,4),axis=0)
        v=v[ConvexHull(v).vertices]
    h=ConvexHull(v)
    found=set()
    dev=0.
    for z in h.equations:
        if max(z[:4])>1.e-8:continue
        a=z[:4]/min(z[:4])
        dev=max(dev,float(np.max(abs(a-np.rint(a)))))
        assert dev<1.e-7
        found.add(tuple(map(int,np.rint(a))))
    for r in sorted(found):
        verify_primitive(np.array(r),groups)
        # A mixed one-soft / one-pair ray must lose a hard direction.
        if sum(r[:2])==1 and sum(r[2:])==1:
            pair=tree[r[2:4].index(1)]
            assert len(pair)==2 and (2+r[1]) not in pair
    return dict(tree=list(map(list,tree)),vertices=len(v),rays=sorted(found),max_rounding=dev)

def run():
    E,G=supports()
    rows=[hull(t,E,G) for t in all_trees()]
    reference=json.loads((ROOT/'results/srv3_fan.json').read_text())['records']
    assert len(rows)==8
    for row in rows:
        obs=sorted(tuple(r['ray']) for r in reference if r['tree']==row['tree'])
        assert row['rays']==obs
        print(row['tree'],row['vertices'],len(obs),row['max_rounding'])
    n=sum(len(r['rays']) for r in rows)
    assert n==len(reference)
    info=dict(method='Minkowski sum + unit simplex. Numerical 4D hull, exact rank check on original exposed faces.',
              command='python src/srv3_hull.py',counts=[len(g) for g in G],number_of_tree_rays=n,
              matches_integer_enumeration=True,all_mixed_one_soft_pairs_exclude_the_soft_leg=True,rows=rows)
    (ROOT/'results/srv3_hull.json').write_text(json.dumps(info,indent=2)+'\n')
    print('total rays',n)
if __name__=='__main__':run()
