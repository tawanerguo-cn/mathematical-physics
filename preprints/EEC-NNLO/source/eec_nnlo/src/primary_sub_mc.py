"""Finite-at-positive-u numerical examples. No integration in u, no u=0 extrapolation."""
from scipy.stats import qmc
import numpy as np
import json,time
from primary_sub import four,local,hard,ROOT


def orient(v,u,z):
    """Flatten the product AB of the Born propagators at fixed S,u."""
    _,_,(_,k,E,ct,_)=four(v,u,z)
    speed=k/E
    y=np.arctanh(speed)
    F=np.tanh(ct*y)
    v=v.copy()
    v[:,1]=(F/speed+1)/2
    return v,y*(1-F**2)/speed


def point(v,u,z,real=True,sector=True):
    v,jac=orient(v,u,z)
    if real:
        if sector:
            # x < y half, exact by primary exchange and equality of integrated
            # maps for every x,y (S fixed). Do not multiply the jacobian again.
            v[:,5]*=.5
        R,B=local(v,u,z,paired=True)
        arr=np.stack((R,B),axis=-1)
    else:arr=hard(v,u,z)[:,:,None]
    arr*=jac[:,None,None]
    if not np.all(np.isfinite(arr)):
        raise FloatingPointError('non-finite integrand. No samples are vetoed.')
    return arr


def estimate(u,z,R=14,H=11,reps=8,seed=30101,sector=True):
    sam=[]
    for j in range(reps):
        sums=[]
        for power,real in [(R,True),(H,False)]:
            n=7 if real else 4
            v=qmc.Sobol(n,scramble=True,seed=seed+2*j+int(real)).random_base2(power)
            sums.append(np.concatenate([point(t,u,z,real,sector)
                      for t in np.array_split(v,2**max(0,power-(12 if real else 10)))]).mean(0))
        sample=np.concatenate(sums,axis=-1)
        sample=np.column_stack((sample,sample.sum(axis=1)))
        sam.append(sample)
    mean=np.mean(sam,axis=0)
    se=np.std(sam,axis=0,ddof=1)/np.sqrt(reps)
    return dict(u=u,z=z,seed=seed,sector=sector,RR_power=R,H_power=H,reps=reps,
                mean=mean.tolist(),se=se.tolist(),replicates=np.array(sam).tolist())


def run():
    start=time.perf_counter()
    points={}
    data={'description':'d/du of the primary square only, a^3 CF^2 TF nf and Born removed, Q=mu=1',
          'limits':'u held strictly positive. No other radiation subsets, no u=0 matching.',
          'columns':['RR-S','3B/2','H','sum'],
          'rows':{'full':['inclusive','C-parameter'],'SS':['ordered secondary pair per dz']},
          'errors':'sample standard error across independent scrambled Sobol nets, not a bound',
          'points':points}
    pts=[('full',.075,None)]+[('SS_'+s,1/512,float(s))
                             for s in (ROOT/'data/nine_z.txt').read_text().split()]
    pts += [('full_005',.05,None),('full_0125',.125,None),('full_0125_other_map',.125,None)]
    for i,(label,u,z) in enumerate(pts):
        p=estimate(u,z,seed=30101+100*i,sector=not label.endswith('other_map'))
        points[label]=p
        print(label,p['mean'],p['se'],round(time.perf_counter()-start,2),flush=True)
        (ROOT/'results/primary_sub_mc.json').write_text(json.dumps(data,indent=2)+'\n')
if __name__=='__main__':run()
