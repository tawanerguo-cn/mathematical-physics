"""Executable cross-check of ca3. Run from project root with PYTHONPATH=src."""
from pathlib import Path
import json, sys, time
import numpy as np
from mpmath import mp
from ca3 import components
from ca3_check import direct
from lo import stripped
from ca3_spin import sample,contraction,helicity,inv,reference
ROOT=Path(__file__).resolve().parents[1]
angles=['0.01','0.05','0.1','0.25','0.5','0.75','0.9','0.95','0.99']

def spin():
    original=reference()
    corrected=reference(False,True)
    sym=reference(True,True)
    ward=antisym=order=summed=bug=0.
    details=[]
    for i in range(24):
        p=sample(i)
        v=inv(p)
        n=np.linalg.norm(helicity(p))
        for kwargs in (dict(photon=[sum(p)]),dict(g3=[p[2]]),dict(g4=[p[3]])):
            ward=max(ward,np.linalg.norm(helicity(p,**kwargs))/n)
        L,R=contraction(p)
        res=contraction(p[[0,1,3,2]])
        scale=max(abs(L),abs(R))
        antisym=max(antisym,abs(res[0]+R)/scale,abs(res[1]+L)/scale)
        order=max(order,abs(L-48*corrected(*v))/scale)
        summed=max(summed,abs((L-R)-96*sym(*v))/scale)
        a,b,c,d,h,f=v
        shift=(7**a-7*a)*c*d*d*f/(6*b*h*(b+c+f)**2*(d+h+f)**2)
        bug=max(bug,abs(original(*v)-corrected(*v)-shift)/max(1,abs(original(*v))))
        if i<3:details.append(dict(seed=i,s=v.tolist(),raw=original(*v),adjusted=corrected(*v),shift=shift,spin=L/48))
    vals=dict(ward=ward,antisym=antisym,L=order,L_minus_R=summed,shift=bug)
    assert max(vals.values())<2e-8,vals
    return dict(events=24,max_errors=vals,examples=details)

def run(fast):
    report=dict(units='a_s^3 CF CA TF nf, sigma0, dz, mu=Q, bare transverse qqgg only',
        entries=['PP Mellin FP','PS Mellin FP','SS','A0/6','sum FP + 19 A0/18 (subtract Aeps/(6eps))'],
        spin=spin(),data=[],rule='tanh-sinh x and 1-y/Y, arguments up to 3.28, h=3.28/N')
    for zz in (['0.5'] if fast else angles):
        with mp.workdps(28):
            low=components(zz)
        with mp.workdps(55):
            vec=components(zz)
            stable=max(abs(a-b)/max(1,abs(b)) for a,b in zip(low,vec))
            assert stable<mp.mpf('1e-26'),stable
            assert abs(stripped(zz)/6-vec[3])<mp.mpf('1e-46')
        row=dict(z=zz,values=[mp.nstr(c,45) for c in vec],stable=mp.nstr(stable,6),direct=[])
        for n in ([20] if fast else [23,39]):
            with mp.workdps(110):
                v=direct(mp.mpf(zz),-n)
                diff=[abs(x-y) for x,y in zip(vec,v)]
                row['direct'].append(dict(N=n,values=[mp.nstr(c,24) for c in v],absolute=[mp.nstr(t,8) for t in diff]))
                print(zz,n,row['direct'][-1]['absolute'],flush=True)
                if n==39:assert max(diff)<mp.mpf('1e-9')
        report['data'].append(row)
    return report

if __name__=='__main__':
    t=time.perf_counter()
    fast='--report' not in sys.argv
    obj=run(fast)
    if not fast:
        (ROOT/'results/ca3_checks.json').write_text(json.dumps(obj,indent=2)+'\n')
    print('seconds',round(time.perf_counter()-t,3))
