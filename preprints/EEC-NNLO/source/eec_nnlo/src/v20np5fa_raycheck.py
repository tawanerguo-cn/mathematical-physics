"""Check the ray formula for all detector labels using the independent spin recursion."""
import numpy as np
from mpmath import mp
from itertools import combinations
from functools import lru_cache
from v20np5fa_ray import Ray,tree_envelope,gaussian
from v20np5fa_spin import evaluate,pack
from v20np5fa_kernels import save

def random5(m,n,z,seed):
    rng=np.random.default_rng(seed)
    p=rng.normal(size=5)+1j*rng.normal(size=5)
    q=rng.normal(size=5)+1j*rng.normal(size=5)
    e=.8*rng.uniform(size=5)
    p[m],q[m]=1,0
    p[n],q[n]=0,1
    k,i,j=[u for u in range(5)if u not in(m,n)]
    p[k]=q[k]=e[k]=1
    while True:
        try:return Ray(z,m,n,p,q,e)
        except AssertionError:
            e[i]/=2;e[j]/=2
            if min(e[i],e[j])<1e-12:raise

def spin5(ray,weights):
    e,w=zip(*weights)
    e=np.array(e,float)
    p,q=[np.tile(np.array(v,complex),(len(e),1))for v in (ray.p,ray.q)]
    D=[ray.p[i]*ray.q[j]-ray.p[j]*ray.q[i]for i,j in combinations(range(5),2)]
    N=evaluate(pack(p,q,e,np.tile(np.array(D,complex),(len(e),1))),1)
    s=e[:,0]*e[:,4]*float(ray.d2[0,4])
    return float(np.dot(np.array(w,float),N*s))

@lru_cache(None)
def nodes(n):
    return np.polynomial.legendre.leggauss(n)

def direct(ray,n,power=1):
    # Original angular measurement flow, not the compactified energy ratio.
    x,w=nodes(n)
    L=mp.log(ray.A)
    ans=[]
    for h,u in zip(x,w):
        s=mp.mpf(h)/2+mp.mpf('.5')
        D=s**power+(1-s)**power
        t=s**power/D
        jac=power*(s*(1-s))**(power-1)/D**2
        E=list(ray.e)
        E[ray.m]=ray.V*mp.expm1(L*t)
        E[ray.n]=ray.U*mp.expm1(L*(1-t))
        ans.append((E,L*u*jac/2))
    return spin5(ray,ans)

def checks():
    top,d=tree_envelope()
    rows=[]
    for z in (.25,.5,.75,.99):
        for l,(m,n) in enumerate(combinations(range(5),2)):
            ray=random5(m,n,z,17851+l)
            y=ray.knots()
            val=spin5(ray,ray.quadrature())
            ref=direct(ray,112,4)
            coarse=direct(ray,96)
            rows.append(dict(z=z,m=m,n=n,seed=17851+l,denominator_count=len(y),nodes=len(y)//2,
                  delta=float(ray.delta),moment=val,graded112=ref,Gauss96=coarse,relative=val/ref-1))
    err=max(abs(v['relative'])for v in rows)
    print('envelope',top,d,'ray error',err,flush=True)
    if err>1e-10:print(sorted(rows,key=lambda v:-abs(v['relative']))[:4],flush=True)
    assert err<1e-10
    return dict(N5_high_energy_power=top,mass_denominators={''.join(map(str,k)):v for k,v in d.items()},
                moment_precision=mp.dps,spin='long double with binary64 inputs',max_relative=err,checks=rows)
if __name__=='__main__':
    with mp.workdps(118):
        save('raycheck',checks())
