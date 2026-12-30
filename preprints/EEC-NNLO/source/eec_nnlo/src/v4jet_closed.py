"""All-angle HPLs, through weight four, for the PP double-decay self interference.
These are gauge-dependent bare terms in RR, not complete color coefficients.
"""
import sympy as s
import mpmath as mp
from functools import lru_cache
from phase_mom3 import ROOT
from v4f_weight4 import smooth_coefficients
from ibp_pp import pp
import json
e,h,Z2,Z3=s.symbols('e h Z2 Z3')
def read(name):return json.loads((ROOT/'results'/(name+'.json')).read_text())
@lru_cache(None)
def factors():
    ratios=read('cdr_decay5')['ratios']+[read('v4jet')['ratio']]
    data={}
    for key,r in zip(('FFf','FAf','FAA'),ratios):
        g=s.cancel((-s.sympify(r)*(h-1)**2*(2*h+1)/(16*h*(3*h-2)*(3*h-1))).subs(h,1-e))
        a=g.series(e,0,4).removeO()
        q=s.expand(a*(1-7*Z2*e**2/2-25*Z3*e**3/3))
        data[key]=[q.coeff(e,k) for k in range(4)]
    return data
def coefficients(z):
    J=smooth_coefficients(z)
    ans={}
    for key,row in factors().items():
        v=[s.lambdify((Z2,Z3),r,'mpmath')(mp.zeta(2),mp.zeta(3)) for r in row]
        ans[key]=[mp.fsum(v[k-j]*J[j] for j in range(k+1)) for k in range(4)]
    return ans
def main():
    print(factors())
    ref={(x['z'],x.get('label','FAA')):x['laurent'] for name in ['cdr_decay_pp','v4jet_pp'] for x in read(name)['points']}
    data=dict(status='unsubtracted RR self cut with m345 both sides, PP only. Not a physical color sum.',
      order=[-3,-2,-1,0],factors={k:list(map(str,v)) for k,v in factors().items()},points={})
    for z in (ROOT/'data/nine_z.txt').read_text().split():
        mp.mp.dps=33;small=coefficients(z)
        mp.mp.dps=56;large=coefficients(z)
        x=pp(z)[0]
        cols={}
        for key,r in large.items():
            dev=max(abs(y-mp.mpf(v))/(1+abs(y)) for y,v in zip(r,ref[z,key]))
            prec=max(abs(y-v)/(1+abs(y)) for y,v in zip(r,small[key]))
            lead=abs(r[0]-x*{'FFf':-16,'FAf':8,'FAA':1}[key]/24)
            cols[key]=dict(laurent=[mp.nstr(t,48) for t in r],MB_delta=float(dev),dps_delta=float(prec),leading_delta=float(lead))
            assert dev<mp.mpf('1e-18') and prec<mp.mpf('1e-30') and lead<mp.mpf('1e-38'),(z,key,cols[key])
        data['points'][z]=cols
        print(z,mp.nstr(large['FAA'],12),max(v['MB_delta'] for v in cols.values()),flush=True)
    (ROOT/'results/v4jet_closed.json').write_text(json.dumps(data,indent=1)+'\n')
if __name__=='__main__':main()
