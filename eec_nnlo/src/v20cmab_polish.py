"""Rank each chart by a configuration difference, then change the map as well as the order."""
import numpy as np
from v20cmab_refine import calc,guard
from v20cmab_sum import part

def select(k,lo,old='22_fine',new='ref:first'):
    name='gluon'if k=='g'else k
    d=np.max(abs(part(name,old)-part(name,new)),axis=(1,2))
    return [int(j)for j in np.argsort(-d)if d[j]>lo]

def polish(parts,profile,lo,limit):
    for k in parts:
        a,b=('22_fine','ref:first')if profile=='focus'else('ref:first','ref:first+focus')
        if profile=='focus3':a,b='ref:first+focus','ref:first+focus+focus2'
        ids=select(k,lo,a,b)
        print(k,profile,len(ids),ids,flush=True)
        calc(k,ids[:limit],profile)

if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument('profile',choices=['focus','focus2','focus3'])
    p.add_argument('lo',type=float)
    p.add_argument('--parts',default='Pqg')
    p.add_argument('--limit',type=int)
    a=p.parse_args()
    guard(905)
    polish(a.parts,a.profile,a.lo,a.limit)

