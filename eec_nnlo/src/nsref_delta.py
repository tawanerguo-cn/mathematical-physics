"""Finite-cut diagnostic only. Estimate the change in the CF^2 Tf nf RV
if the complement is replaced with an actual external-leg ordering.
"""
from scipy.stats import qmc
from scipy.special import expit
import numpy as np
import json,argparse
from nsref import OUT

def c40(a,b,c,d,e,f):
    r,s,t=a+b+d,b+c+f,d+e+f
    W=(a+c+d+f)*(a*f-c*d)
    return -(2*b*(a+d)*(c+f)/(r*s)+(W+b*e*(c-a-d-f))/(r*t)
             +(-W+b*e*(a-c-d-f))/(s*t)+2*e*(b*e-(a+c)*(d+f))/(t*t))/(2*d*f)

def generator(arg,cut,flip=False):
    u,v,w,beta,phi=arg.T
    R=np.log((1-3*cut)/(3*cut))
    x=expit(R*(2*u-1))
    jac=2*R*(x*(1-x))**2
    for a in [v,w,beta]:
        jac*=np.pi/2*np.sin(np.pi*a)
    D,E,t=[np.sin(np.pi*a/2)**2 for a in (v,w,beta)]
    jac*=1-D
    E*=(1-D);F=1-D-E
    A,H=D+E,E+F
    Z=E/(A*H)
    V=t*(1-Z)+(1-t)*Z-2*np.sqrt(np.maximum(t*(1-t)*Z*(1-Z),0))*np.cos(np.pi*phi)
    a,c=x*A*t,x*H*V
    b=x-a-c
    d,e,f=(1-x)*D,(1-x)*E,(1-x)*F
    pairs=[a,b,c,d,e,f]
    # The reverse map (4321) is deliberately NOT used. The comparison is
    # with the single ordering, or (2143) which also leaves s34 invariant.
    if flip:
        pairs=pairs[::-1]
    a,b,c,d,e,f=pairs
    energies=[a+b+c,a+d+e,b+d+f,c+e+f]
    K=np.minimum.reduce(pairs)>=cut
    J=0
    for p,(i,j) in zip(pairs,[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]):
        J+=p*(1-p/(energies[i]*energies[j]))
    h=-10/9+2*np.log(f)/3
    base=2*h*J*jac*K
    return np.array([np.mean(base*q) for q in (c40(*pairs),c40(a,e,d,c,b,f),c40(*pairs[::-1]))])

def run(power,rep,seed):
    raw=[]
    for j in range(rep):
        pts=qmc.Sobol(5,seed=seed+j,scramble=True).random_base2(power)
        assert np.all((pts>0)&(pts<1))
        raw.append([generator(pts,cut) for cut in (1e-6,1e-7)])
    raw=np.asarray(raw)
    assert np.isfinite(raw).all()
    vals=raw[:,:,0]-raw[:,:,2]
    check=raw[:,:,0]-raw[:,:,1]
    def mean(x):
        return dict(mean=x.mean(axis=0).tolist(),err=(x.std(axis=0,ddof=1)/np.sqrt(rep)).tolist())
    out=dict(power=power,rep=rep,seed=seed,cuts=[1e-6,1e-7],columns=['1234','2143','dual'],
             I0_change_if_raw_replaces_dual=mean(vals),I0_change_between_cuts=mean(vals[:,1]-vals[:,0]),
             test1234_minus_2143=mean(check),raw=raw.tolist())
    print({k:v for k,v in out.items() if k!='raw'})
    (OUT/'nsref_delta.json').write_text(json.dumps(out,indent=2)+'\n')
    return out
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--power',type=int,default=17)
    p.add_argument('--rep',type=int,default=16)
    p.add_argument('--seed',type=int,default=48769)
    a=p.parse_args()
    run(a.power,a.rep,a.seed)
