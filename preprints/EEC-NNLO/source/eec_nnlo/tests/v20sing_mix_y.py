"""Validation of the mixed-angle scalar y integration and the absolute phase normalization."""
from v20sing_mix import *
from numpy.polynomial.legendre import leggauss

def angular_check(rec):
    t,q,z=(Q(rec[k])for k in ('t','q','z'))
    f=Mixed(t,q,z)
    target=R(rec['high'])
    # Direct Li2 and log at each integration node. No derivatives of the scalar boxes.
    a=f.cuts();N=36
    x,w=leggauss(N);ans=C(0)
    for lo,hi in zip(a,a[1:]):
        for c,v in zip(x,w):
            ans+=f.point((lo+hi)/2+float(c)*(hi-lo)/2)*float(v)*(hi-lo)/2
    return dict(t=str(t),q=str(q),z=str(z),N=N,direct=ans.real.str(27),error=float(abs(ans.real-target).upper()))
def run():
    ctx.dps=96;ctx.cap=5
    phase=(1-Q(1,2)-Q(1,3)+Q(1,4))/20-(1-Q(2,3)+Q(1,5))/48
    assert phase==Q(7,720)==(4-4*Q(3,10))/(12*2*12)
    tab=json.loads((root/'results/v20sing_mixcheck.json').read_text(encoding='utf-8'))
    data=[]
    for rec in tab:
        row=angular_check(rec)
        print(row,flush=True)
        data.append(row)
    (root/'results/v20sing_mix_y.json').write_text(json.dumps(dict(phase=str(phase),points=data),indent=1)+chr(10),encoding='utf-8')
    assert max(r['error']for r in data)<1e-10
if __name__=='__main__':run()
