"""Deterministic grid of enclosures, including a separate raw 4-body comparison."""
from ex3_solve import *
import mpmath as mp
import nlo
def enclose(cases,path):
    precision.dps=100
    mp.mp.dps=95
    previous=json.loads((ROOT/'results/exch.json').read_text())['runs']['n52_p5']
    out={'convention':'X in CF(CA-2CF)TFnf, Born, mu=Q, a=alpha_s/(2pi), dz',
         'radii':'Includes rounding and series tail bounds for GPL evaluation, not uncertainty of input physics.',
         'prior_grid':'results/exch.json n52_p5, three-dimensional integration in long double',
         'points':{}}
    def tx(x):return x.mid().str(90,radius=False)
    def enclosure(s):
        return {'real_center':tx(s.real),'imag_center':tx(s.imag),'radius':(s.rad()*2).upper().str(12,radius=False)}
    for arg,n,r,h,p in cases:
        t=time.time()
        z=mp.mpf(arg)
        B,L,C=solve(arg,n,r,h,p)
        exact=nlo.identical(z)
        check=previous.get(arg,{})
        row={'z':arg,'nmax':n,'ratio':r,'arc':h,'anchor':p or 'automatic','dps':precision.dps,
             'B':enclosure(B),'log_integral':enclosure(L),'C':enclosure(C),
             'B_minus_NLO':mp.nstr(mp.mpf(tx(B.real))-exact,24)}
        assert all(s.is_finite() and s.imag.contains(0) for s in (B,L,C))
        assert B.real.contains(arb(mp.nstr(exact,90)))
        if check:row.update(C_minus_direct=mp.nstr(mp.mpf(tx(C.real))-mp.mpf(check['C']),16))
        print(arg,n,'B',str(B.real),'C',str(C.real),'delta B',row['B_minus_NLO'],'delta C',row.get('C_minus_direct','?'),'dt',time.time()-t,flush=True)
        out['points'].setdefault(arg,[]).append(row)
        path.write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':
    enclose([(a,106,.32,.2,None) for a in ('0.5','0.01','0.99','0.05','0.95','0.1','0.9','0.25','0.75')],ROOT/'results/ex3_cert.json')
