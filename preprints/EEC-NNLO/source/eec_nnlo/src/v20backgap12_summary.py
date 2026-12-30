"""Combine projected toric integrals and independent exact Gaussian masters."""
from v20backgap12_pre import results,colors,Q
from functools import lru_cache
from math import pi,log
from fractions import Fraction
import json,numpy as np
def read(name):
    return json.loads((results/(name+'.json')).read_text(encoding='utf8'))
@lru_cache(None)
def F(txt):
    import sympy as s
    return float(s.sympify(str(txt)))
def corr(k):
    tab={}
    source=read("v20backdual")['totals'][str(k)]
    tab['dual']=np.array([[F(x)for x in source[str(c)]]for c in range(7)])
    for d in [5,6]:
        for kind in ['zero','flip']:
            if kind=='flip'and (k,d)==(2,6):continue
            t=read(f'v20backrrone_{kind}_{k}_{d}')
            vals=np.array([[[F(h.get(c,{}).get(str(j),0))for j in range(-4,1)]for c in colors]for h in t.values()])
            if len(vals):tab[f'{kind}_{d}']=vals.sum(0)
    return tab
def analyze(k,z=3,method='mix',grid='18_26'):
    t=read(f'v20backgap12_{method}_{k}_{z}_{grid}')
    table=read(f'v20backgap12_mix_{k}_3_18_26')
    print(k,z,len(t),'missing',set(table)-set(t))
    q=corr(k);G=sum(q.values())
    N=np.array(list(np.asarray(q['values'])for q in t.values()))
    v=N.sum(0)
    print('high residues',np.max(abs(v[-1,:,:3])))
    y=v[:,:,3:]+G[:,:5-z][None,:,:]
    print('sum',y[-1].T)
    print('maxdiff',np.max(abs(y[0]-y[-1]),axis=0))
    print('error maxsum',abs(N[:,0]-N[:,-1]).sum(0).max(0))
    return y

if __name__=='__main__':
    for k in (3,2):analyze(k)
