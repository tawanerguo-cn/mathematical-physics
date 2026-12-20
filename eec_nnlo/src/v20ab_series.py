"""Energy-fraction integration of the complete mixed and SS tensors.

For fixed nondegenerate (S,A,B,u), an absolutely convergent Taylor series
with exactly integrated coefficients replaces the last primary decay energy.
"""
import json,time
import numpy as np
from flint import ctx,arb,arb_series
from v20ab_kernel import op
from v20ab_build import ROOT,bind
from v20ab_grid import gauss

def taylor(event,n=80,dps=180):
    S,A,B,u=map(str,event)
    with ctx.workdps(dps):
        save=ctx.cap
        try:
            ctx.cap=2*n+1
            x=arb_series([.5,.5])
            p,s=op(*map(arb,[S,A,B,u]),x,lambda z:z.sqrt(),lambda z:z.log())
            tensors=p+s
            return [ [v[j]/(j+1) for v in tensors] for j in range(0,2*n+1,2)]
        finally:ctx.cap=save
def check(pts=None,n=60):
    pts=pts or [(.4,.15,.4,.05),(.13,.36,.31,.2),(.1,.18,.6,.12)]
    batch=bind(True)
    out=[]
    for event in pts:
        t=time.time()
        a=taylor(event,n)
        def gl(k):
            x,w=gauss(k)
            d=np.column_stack([x*0+v for v in event]+[x])
            return w@batch(d)
        val=gl(64)
        row=dict(event=event,reference=val.tolist(),GL_change=float(max(abs(val-gl(48)))),checks=[])
        with ctx.workdps(80):
            for k in [4,10,20,40,n]:
                v=[sum(b) for b in zip(*a[:k+1])]
                if not all(w.is_finite() for w in v):raise ArithmeticError(event,k,v)
                y=np.array(list(map(float,v)))
                err=float(max(abs(y-val)/(1+abs(val))))
                row['checks'].append(dict(max_power=2*k,series=[w.str(25) for w in v],
                     scaled_error=err,max_radius=float(max(w.rad() for w in v))))
        print(event,[p['scaled_error'] for p in row['checks']],time.time()-t,flush=True)
        out.append(row)
    (ROOT/'results'/'v20ab_series.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n',encoding='utf-8')
if __name__=='__main__':check()
