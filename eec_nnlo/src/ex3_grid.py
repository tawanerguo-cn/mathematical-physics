"""All-angle check against the published NLO formula and raw four-body integration."""
import mpmath as mp
import nlo
from ex3_solve import *
def mpval(x):return mp.mpf(x.mid().str(90,radius=False))
def txt(x):return mp.nstr(x,70)
def grid(cases):
    precision.dps=100
    mp.mp.dps=93
    previous=json.loads((ROOT/'results/exch.json').read_text())['runs']['n52_p5']
    out={}
    for arg,n,r,h,p in cases:
        t=time.time()
        z=mp.mpf(arg)
        B,L,C=solve(arg,n,r,h,p)
        mB,mL,mC=[mpval(s.real) for s in (B,L,C)]
        exact=nlo.identical(z)
        check=previous.get(arg,{})
        row={'z':arg,'nmax':n,'ratio':r,'arc':h,'anchor':p or 'automatic','dps':precision.dps,
             'B':txt(mB),'log_integral':txt(mL),'C':txt(mC),'B_minus_NLO':txt(mB-exact),
             'max_imag':txt(max(abs(mpval(s.imag)) for s in (B,L,C))),
             'max_ball_radius':txt(max(mpval(s.rad()) for s in (B,L,C)))}
        if check:row.update(C_minus_direct=txt(mC-mp.mpf(check['C'])))
        print(arg,n,'B',txt(mB),'C',txt(mC),'delta B',mp.nstr(mB-exact,6),'delta C',row.get('C_minus_direct','?')[:10],'imag',row['max_imag'][:8],row['max_imag'][-4:],'dt',time.time()-t,flush=True)
        out.setdefault(arg,[]).append(row)
        if len(out[arg])>1:row['C_minus_first']=txt(mC-mp.mpf(out[arg][0]['C']))
        (ROOT/'results/ex3_grid.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':
    grid([(a,n,r,h,p) for a in ('0.5','0.1','0.9','0.01','0.99') for n,r,h,p in [(68,.34,.2,None),(115,.31,-.23,'21/50')]])
