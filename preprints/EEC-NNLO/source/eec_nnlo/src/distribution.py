"""Closed-interval coefficient of CF*(TF*nf)^2. Global plus on [0,1]."""
from functools import lru_cache
from pathlib import Path
import json
import mpmath as m
import sympy as s
import endpoints as ep
from eec import Cff

ROOT=Path(__file__).resolve().parents[1]
@lru_cache(None)
def terms(L=0,normalized_total=False):
    """Exact coefficients; L=log(mu^2/Q^2), symbolic or rational."""
    L=s.sympify(L)
    def proj(c,n=3):return s.expand(c).coeff(ep.CF).coeff(ep.F,n-1)
    e=ep.coefficients(3,scale_log=L,normalized_total=normalized_total)
    # 1/R maps this color's two deltas to V_i - R_ff/2, open part unchanged.
    inputs=json.loads((ROOT/'results/moments_v0.json').read_text())['leading_nf']
    vals=[s.sympify(a['delta']) for a in inputs]
    for n in (1,2):assert s.expand(vals[n-1]-proj(ep.v0(n),n))==0
    delta=vals[2]-4*L*vals[1]/3+4*L**2*vals[0]/9
    if normalized_total:delta-=proj(ep.coefficients(3,scale_log=L)['total'])/2
    return {'small':[proj(x) for x in e['small']],'back':[proj(x) for x in e['back']],
            'v0':s.expand(delta),'v1':proj(e['v1']),'total':proj(e['total'])}

def action(fun,L=0,n=24,digits=20,normalized_total=False):
    """Numerical action on a smooth callable, GL on two half intervals.
    Returns (global-plus result, linear interpolation subtraction result).
    n and 2*n should be compared by the caller. 'digits' controls pointwise precision.
    """
    with m.workdps(digits+36):
        val=terms(L,normalized_total)
        def real(t):return m.mpf(str(t.evalf(m.mp.dps)))
        lo,hi=([real(t) for t in val[k]] for k in ('small','back'))
        x0=fun(m.mpf(0));x1=fun(m.mpf(1))
        result=real(val['v0'])*x0+real(val['v1'])*x1
        other=real(val['total'])*(x0+x1)/2
        nodes,weights=m.gauss_quadrature(n,'legendre')
        for x,w in zip(nodes,weights):
            t=(1+x)/2;d=t**5/2
            for z in (d,1-d):
                fac=5*w*t**4/4;fx=fun(z)
                s0=m.polyval(lo[::-1],m.log(z))/z
                s1=m.polyval(hi[::-1],m.log1p(-z))/(1-z)
                bulk=Cff(m.nstr(z,digits+30),digits+8,L=real(s.sympify(L)))
                result+=fac*(bulk*fx-s0*x0-s1*x1)
                other+=fac*bulk*(fx-(1-z)*x0-z*x1)
        return +result,+other
if __name__=='__main__':
    def out(d):
        return {k:list(map(str,v)) if isinstance(v,list) else str(v) for k,v in d.items()}
    l=s.Symbol('L')
    data=dict(Born_at_Q=out(terms()),Born_general=out(terms(l)),normalized_total_general=out(terms(l,True)))
    (ROOT/'results/nf2_distribution.json').write_text(json.dumps(data,indent=2))
    print(data['Born_at_Q'])
