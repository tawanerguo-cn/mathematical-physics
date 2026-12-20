"""Born-normalized stripped C_F^2 T_F n_f. Open z, mu = Q.

The finite sums have no phase-space integrations. Accuracy outside the tabulated
angles must be assessed by changing the per-chart orders and coordinate maps.
"""
from __future__ import annotations
import json,math,sys,time
from pathlib import Path
from functools import lru_cache
from fractions import Fraction
from flint import arb,ctx
import numpy as np
from v20ab_pureangles import primary,secondary,ppfile,ssfile
from v20ab_psangles import path,solve,verify_support
from v20ab_allps import label,ROOT
RES=ROOT/'results'
def read(p):return json.loads(p.read_text(encoding='utf-8'))
@lru_cache(None)
def known(z):
    return next((r for r in read(RES/'v20ab_closure.json') if r['z']==z),None)

def other(z,n=28,digits=14,use_reference=True):
    dest=RES/f'v20ab_any_other_{label(z)}.json'
    if use_reference:
        v=known(z)
        if v is not None:
            return dict(known=v['known_except_real_series'],expected=v['expected_poles_minus3_to_minus1'],
                        H=v['all_H'],base=v['v3_base'],cached=True)
        if dest.exists():
            v=read(dest)
            if v['finite_n']==n and v.get('digits',14)==digits:return v
    from v20ab_offset import analytic
    import v20ab_softall as soft,v20ab_coll as col
    from v20ab_hpp import run as hpp
    from v20ab_hss import solve as hss
    from v20ab_hps import run as hps
    from series3 import fields
    f=fields(z,digits=digits)
    coeff=[float(v)*2/3 for v in f['soft_mass_poly']]
    start=time.time()
    with ctx.workdps(80):
        x=arb(str(z))
        target=arb(10)**(-digits)
        s=32;c=64
        while not soft.major(x,s)<target:s+=8
        while not col.bound(x,c)<target:c+=32
        a,stail=soft.solve(z,s);b=col.solve(z,c,85)
        v=[u+w for u,w in zip(a,b)]
        L=(x/(1-x)).log()
        zeta2=arb.pi()**2/6
        contact=-v[0]*(arb(3).zeta()+L*zeta2)
        remainder=float(v[3]+contact+analytic(z,digits+4)[-1])
        expected=[2*coeff[2]-float(v[0]),-coeff[1]-float(v[1]),coeff[0]-float(v[2]+v[0]*zeta2)]
        e=(1-z)**.25
        spec=[(n+8,0,e,1),(n+8,0,1/e,1/e**2),(n+8,0,1/e,e)]
        p=hpp(z,spec,verbose=False)
        s0=sum(hss(z,n+6,alternate='lowz' if z<=.1 else True))
        q=hps(z,n,squared=True)
        H=float(s0)+float(arb(p['fp']))+q['coeffs'][-1]
        hpole=float(arb(p['pole']))+q['coeffs'][1]
        value=dict(known=float(f['base'])+H+remainder,expected=expected,H=H,base=float(f['base']),
                    other_transfer=remainder,H_pole_diff=hpole-2*float(f['H0'])/3,soft_n=s,col_n=c,
                    finite_n=n,digits=digits,cached=False,seconds=time.time()-start)
        dest.write_text(json.dumps(value,indent=2,allow_nan=False)+'\n',encoding='utf-8')
        return value

def get_or_run(dest,func,save=True):
    if dest.exists():return read(dest)
    v=func()
    if save:dest.write_text(json.dumps(v,allow_nan=False,separators=(',',':'))+'\n',encoding='utf-8')
    return v

def components(z,quality=0,save=True,use_reference=True):
    z=float(z)
    if not 0<z<1:raise ValueError('Open interval required')
    if z==.5 and quality==0 and use_reference:
        v=read(RES/'v20ab_half.json')
        return dict(z=z,PP=v['primary_nu_minus4_to_zero'],PS=v['PS_nu_minus3_to_zero'],
                    SS=sum(v['SS_low_high']),real=v['full_real_nu_minus3_to_zero'],
                    known=v['known_except_real'],FFf=v['FFf'],pole_error=v['pole_differences'],
                    source='v20ab_half.json')
    resultpath=RES/f'v20ab_any_{label(z)}_{quality}.json'
    k=other(z,n=max(25,27+quality),use_reference=use_reference)
    pp=get_or_run(ppfile(z,quality),lambda:primary(z,quality),save)
    ss=get_or_run(ssfile(z,quality),lambda:secondary(z,quality),save)
    rr=get_or_run(path(z,quality,'r'),lambda:solve(z,quality,True),save)
    rg=get_or_run(path(z,quality,'g'),lambda:solve(z,quality,False),save)
    rows=rr['charts']+rg['charts']
    assert len(pp['charts'])==36 and len(ss['charts'])==40 and [v['i'] for v in rows]==list(range(134))
    P=pp['coeffs'];T=[math.fsum(v['series'][j] for v in rows) for j in range(4)]
    vals=[a+b for a,b in zip(P[1:],T)]
    vals[-1]+=ss['value']
    errs=[a-b for a,b in zip(vals,k['expected'])]
    d=dict(z=z,quality=quality,PP=P,PS=T,SS=ss['value'],real=vals,known=k['known'],FFf=vals[-1]+k['known'],
           pole_error=errs,expected=k['expected'],other=k,
           PS_embedded_abs_sum=sum(abs(v) for a in rows for v in a['tail']),
           SS_embedded_abs_sum=sum(abs(v) for a in ss['charts'] for v in a['tail']))
    if save:resultpath.write_text(json.dumps(d,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    return d

def evaluate(z,quality=0,use_reference=True):
    """Use the best available directional sums, or generate a new open-angle point.
    Positive quality adds that many orders per axis in an independent baseline run.
    """
    z=float(z)
    if quality==0 and use_reference:
        dest=RES/'v20ab_nine.json'
        if dest.exists():
            for d in read(dest):
                if d['z']==z:return d
        fresh=RES/f'v20ab_fresh_{label(z)}.json'
        if fresh.exists():return read(fresh)
    return components(z,quality,use_reference=use_reference)
def value(z,quality=0):
    return evaluate(z,quality)['FFf']
if __name__=='__main__':
    for arg in sys.argv[1:]:
        if not arg.startswith('-'):
            z=float(arg);a=evaluate(z,use_reference='--fresh' not in sys.argv)
            print(z,a['FFf'],a['pole_error'],flush=True)
