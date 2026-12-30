"""24 energy sectors with shifted Legendre moments. Independent of all three ray IBPs."""
from v20rfdbl_ind import angular,rows,colors,load,save
from v20jetind_check import sector
from itertools import permutations
from time import monotonic
import numpy as np
import sympy as sy
import sys

def prepare(T):
    cols=[];seen={};groups=set()
    for (o,idx,i,M),v in T.items():
        P=M[:-1]
        delta=M[-1]+5
        factors=[1,2,4,7,6,8,11,9 if o else 10,3,15]
        m=tuple(sorted((x,r)for x,r in zip(factors,P+(1-sum(P)-delta,delta))if r))
        if m not in seen:seen[m]=len(seen)
        assert not o or i==3
        groups.add(idx)
        cols.append((seen[m],i+int(o),idx,[float(w)for w in v.coeffs()]))
    return list(seen),cols,sorted(groups)

def run(T,n,m=20,r=.035):
    t=monotonic()
    data=prepare(T)
    bs=r*np.exp(2j*np.pi*np.arange(m//2+1)/m)
    v=sum(sector(p,n,data,bs)for p in permutations(range(4)))
    v[1:-1]*=2
    a=np.array([((bs[:,None]**(5-k))*v).sum(0).real/m for k in range(6)]).T
    ref={(tuple(row['label']),row['color']):np.array([float(sy.sympify(row['b'].get(str(k),'0')))for k in range(-5,1)])
         for row in load(1,'ind')}
    groups=[]
    for (idx,c),x in zip(data[2],a):
        y=ref[idx,colors[c]]
        e=abs(x-y)/(1+abs(y))
        groups.append(dict(label=idx,color=colors[c],values=x.tolist(),errors=e.tolist(),scaled=float(np.max(e))))
    worst=max(z['scaled']for z in groups)
    print(n,len(data[0]),worst,round(monotonic()-t,2),flush=True)
    return dict(n=n,m=m,r=r,rows=groups,scaled=worst)

if __name__=='__main__':
    from v20rfguard import guard
    guard(720)
    T=angular(rows(1,'ind',original=0))
    if 'small'in sys.argv:T={a:w for a,w in T.items()if a[1][-1]in (3,4,6)}
    values=[]
    for n in [int(k)for k in sys.argv[1:]if k.isdigit()]or [11,15]:
        values.append(run(T,n))
        save(1,'ind_check'+('_small'if 'small'in sys.argv else ''),values)

