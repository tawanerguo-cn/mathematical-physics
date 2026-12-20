"""Construct the finite terms of the common-index singlet series.
Tensor products on the four-body sectors; equal cell counts in seven
dimensions for the matched five-body sum. The optional saturation is
part of the deterministic convergence proof, with its effect recorded.
"""
import numpy as np, math, time, json, argparse
from scipy.stats import qmc
from scipy.special import hyp2f1
from v20sing import weights4,weights5,R,vv
from v20sing_quad import grids

def five(z,k,seed):
    # 7k asymptotic net bits, at most 1 additional bit at these small levels.
    # For each new level at most 2^17 evaluation points reside in memory.
    if k<1 or k>7:raise ValueError('the floating runner supports levels 1 through 7')
    power=[0,7,15,22,28,35,44,49][k]

    gen=qmc.Sobol(7,scramble=True,bits=52,seed=seed)
    # Check the affine binary projection by rank, avoiding a length n^7 table.
    # SciPy's integer columns store the leading bits of each generated coordinate.
    rows=[]
    for j in range(7):
        for t in range(k):
            B=(gen._sv[j,:power]>>(51-t))&1
            rows.append(sum(int(u)<<i for i,u in enumerate(B)))
    for i in range(power):
        pick=next((j for j,u in enumerate(rows) if (u>>i)&1),None)
        if pick is not None:
            pivot=rows.pop(pick)
            rows=[u^pivot if (u>>i)&1 else u for u in rows]
    if rows:raise ValueError('insufficient digital net rank')
    counts=np.zeros(1<<(7*k),dtype=np.int32) if k<=3 else None
    steps=1<<min(power,16)
    weights=1<<(k*np.arange(7))
    cap=1024.*2**(k/2)
    runs=np.zeros(4);raw=np.zeros(4);hit=0;peak=0.
    for i in range((1<<power)//steps):
        v=gen.random(steps)
        labels=np.floor(v*(1<<k)).astype(np.int64)@weights
        if counts is not None:np.add.at(counts,labels,1)
        y=weights5(v,z)
        raw+=y.mean(0)
        hit+=int(np.sum(abs(y)>cap))
        peak=max(peak,float(np.max(abs(y))))
        runs+=np.clip(y,-cap,cap).mean(0)
    target=1<<(power-7*k)
    if counts is not None:assert int(counts.min())==int(counts.max())==target
    sums=runs*(steps/(1<<power))
    phase=hyp2f1(3,3,8,z)/322560
    return dict(level=k,power=power,occupancy=target,seed=seed,capped=hit,peak=peak,cap=cap,
        means=sums.tolist(),unmodified=(raw*(steps/(1<<power))).tolist(),total=float(sum(sums[:3])),
        phase5=phase,phase_error=float(sums[3]-phase))

def four(z,n):
    cap=1024.*n**.125
    raw=[];runs=[];hit=0;peak=0.
    for v,w in grids(n):
        y=weights4(v,z)
        raw.append(w@y)
        peak=max(peak,float(np.max(abs(y))))
        hit+=int(np.sum(abs(y)>cap))
        runs.append(w@np.clip(y,-cap,cap))
    sums=np.sum(runs,axis=0)
    phase=hyp2f1(3,3,7,z)/360
    return dict(n=n,capped=hit,peak=peak,cap=cap,means=sums.tolist(),
        unmodified=np.sum(raw,axis=0).tolist(),total=float(sum(sums[:7])),
        phase4=phase,phase_error=float(sums[7]-phase))

def run(args):
    file=R/('v20sing_'+args.name+'.json')
    data={'scope':'One finite deterministic sequence for stripped singlet. No rigorous numerical truncation constant.',
          'channels4':['Bqq','Bqg','Bgg','Fsame','Fcross','Gsame','Gcross','phase4'],
          'channels5':['RRsame','RRcross','RRqg','phase5'],'points':{}}
    def save():file.write_text(json.dumps(data,indent=1,allow_nan=False)+'\n',encoding='utf-8')
    for t in args.z:
        z=float(t)
        if not 0<z<1:raise ValueError('open angle')
        c=data['points'][t]={'vv':vv(t),'levels':[]}
        for k in args.levels:
            start=time.perf_counter()
            b=four(z,1<<k);r=five(z,k,args.seed)
            S=math.fsum([b['total'],r['total'],*c['vv'].values()])
            print(t,k,S,b['total'],r['total'],b['peak'],r['peak'],time.perf_counter()-start,flush=True)
            c['levels'].append(dict(k=k,four=b,five=r,S=S,SU3_nf5=S*40/99))
            save()
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('z',nargs='+')
    p.add_argument('--name',default='series')
    p.add_argument('--levels',type=int,nargs='+',default=[1,2,3])
    p.add_argument('--seed',type=int,default=4782067)
    run(p.parse_args())

