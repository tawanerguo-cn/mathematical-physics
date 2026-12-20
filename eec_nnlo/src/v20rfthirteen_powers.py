"""Machine-readable Laurent series for every N=1 unit.

Powers below the reported lower bound vanish by the common Newton fan.
For remaining powers, shell() evaluates one finite, rationally weighted
term of the convergent series in derivations/v20rfthirteen.md.
"""
from collections import defaultdict
from functools import lru_cache
from math import factorial
import json
import numpy as np
import sympy as sy
from v20rfthirteen import cases,degree,emit,results,Rat
from v20rfthirteen_children import children,ticket
from v20rfamix_base import denominator
from v20rfthirteen_fan import geometry,energy,terms,tensors0,coords,pref,Pull

def units():
    for i,u in enumerate(cases()):yield str(i),u
    for tag in ('S','J','direct'):
        for _,k,d in children(tag):yield ticket(tag,k),(k,d)

@lru_cache(None)
def support(p,masks):
    R,L,_,_,polys=geometry(p,masks)
    incidence=np.zeros((len(R),len(Pull(R,polys))),dtype=np.int8)
    for i,cone in enumerate(Pull(R,polys).cones()):
        incidence[list(cone),i]=1
    return R,L,incidence

def bounds(key,data,cut=None):
    I,p,J=key
    M=tuple(sorted(set(J)))
    V,L,C=support(p,M)
    # Bound the derivative polynomial independently on each ray. Taking
    # these independent minima can only overestimate the number of poles.
    @lru_cache(None)
    def changes(D):
        X=[]
        for u,f,T,a in tensors0(I,p,D):
            if not T:continue
            H=u*L[:,0]+f*L[:,1]+(V@np.array([t for t,_ in T]).T).min(1)
            X.append((H,next(k for k,v in enumerate(a.coeffs())if v)))
        return np.min([h for h,j in X],axis=0),min(j for h,j in X)+int(len(I)-sum(D)>=3)
    fixed=L[:,3:]@np.array([-J.count(m)for m in M],dtype=np.int64)
    B={};ev={};near=defaultdict(list)
    for c,rows in data.items():
        for j,X,D,w,idx in rows:
            if (X,D)not in ev:
                H,v=changes(D)
                r=V@np.array(energy(key,X,D))+H+fixed+(-5+degree(I,J,X))*L[:,2]
                ev[X,D]=v-1-int(((r<=0).astype(np.int8)@C).max())
            b=j+ev[X,D]
            B[str(c)]=min(b,B.get(str(c),b))
            if cut is not None and b<=cut:near[c].append((j,X,D,w,idx))
    return B if cut is None else near

def shell(row,c,l):
    assert l>=0
    row=str(row)
    key,data=next(t for k,t in units()if k==row)
    d=len(coords(key[1]))
    T,g=terms(key,data[int(c)],l)
    weight=T[l]
    if not row.isdecimal():
        weight/=denominator(row.split(':')[0],Rat([0,1]))
    pf=pref(d+1)
    u=[sum(pf[j]*g**(i-j)/factorial(i-j)for j in range(i+1))for i in range(d+2)]
    return {j-d-1:sy.expand(sum(sy.Rational(str(weight[i]))*u[j-i]for i in range(j+1)))for j in range(d+2)}

def main():
    fan=json.loads((results/'v20rfthirteen_fan.json').read_text('utf8'))
    assert not fan['unshifted']
    tab={}
    for row,(key,U)in units():
        info=fan['rows'][row]
        assert list(key[0])==info['I'] and list(key[1])==info['p'] and list(key[2])==info['J']
        B=bounds(key,U)
        assert B.keys()==info['count'].keys()
        tab[row]=B
    assert tab.keys()==fan['rows'].keys()
    for fname in ('rows','children'):
        path=results/f'v20rfthirteen_{fname}.json'
        if not path.exists():continue
        done=json.loads(path.read_text('utf8'))
        for row,z in done.items():
            for c,B in z['b'].items():
                assert tab[row][c]<=min(map(int,B),default=100),(row,c,tab[row][c],list(B))
    print(len(tab),sum(len(x)for x in tab.values()),flush=True)
    emit(results/'v20rfthirteen_powers.json',dict(
        N=1,convention='K, b=-epsilon. For unit (row,c) the exact Laurent coefficient of b^i is zero below lower[row][c]. For lower[row][c]<=i<=0, sum v20rfthirteen_powers.shell(row,c,l)[i] over l>=0. S/J/direct include the corresponding inverse factors.',
        source='v20rfthirteen_fan.json',lower=tab))
if __name__=='__main__':main()
