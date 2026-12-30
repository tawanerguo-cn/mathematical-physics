"""Logarithmic change induced by raw LNF instead of the Dirac trace, no change to EERAD3.
Common cut s_ij>lambda. Interior EEC only. The output is a diagnostic, not a QCD prediction.
"""
import json,itertools
from pathlib import Path
import numpy as np
from scipy.special import roots_legendre
from ca3_spin import reference
root=Path(__file__).resolve().parents[1]

def residue(A,C,H,t):
    delta=(7**(t*A)-7*t*A)/(6*H*(1-t*(A+C))**2)
    return delta*t*(1-t)**3*A*A,delta*t*t*(1-t)**2*A*C

def local():
    raw=reference(False,False)
    corrected=reference(False,True)
    samples=[]
    for A,C,t in [(0.31,0.27,0.38),(0.7,0.2,0.8),(0.95,0.02,0.7)]:
        H=1-A-C
        b,h=residue(A,C,H,t)
        err=[]
        for cut in [1e-4,1e-6,1e-8,1e-10]:
            u,v,w=[q*(1-cut) for q in (A,C,H)]
            rho=cut*w/(u*v)
            r=rho+(1-2*rho)*t  # cos(phi)=0
            ev=[(t*u,cut,r*v,(1-t)*u,w,(1-r)*v),
                (t*u,w,(1-t)*u,r*v,cut,(1-r)*v)]
            val=[cut*(raw(*q)-corrected(*q)) for q in ev]
            err.append([abs(val[0]-b),abs(val[1]-h)])
        samples.append(dict(A=A,C=C,t=t,Rb=b,Rh=h,abs_errors=err))
        assert max(err[-1])<3e-7 and max(err[-1])<0.02*max(err[-2])
    return samples

def slope(z,n):
    q,w=roots_legendre(n)
    # x and t concentrated at both endpoints.
    x=np.sin(np.pi*(q+1)/4)**2
    dx=w*np.pi*np.sin(np.pi*(q+1)/2)/4
    u=1-z*x
    y=(1-x)/u
    g=z*x*y
    jac=(x*y)**2/(2*u)
    # Six assignments to ordered A,C,H for the three measured pairs, average orientations.
    ans=np.zeros(2)
    for a,c,h in itertools.permutations((g,1-y,1-x)):
        r=residue(a[:,None],c[:,None],h[:,None],x)
        for j in (0,1):
            ans[j]+=np.sum(r[j]*dx*(dx*jac/2)[:,None])
    return ans

if __name__=='__main__':
    rows=[]
    for z in [.01,.05,.1,.25,.5,.75,.9,.95,.99]:
        vals=[slope(z,n) for n in [64,144,336]]
        err=np.max(abs(vals[1]-vals[2]))
        print(z,vals[-1].sum(),err)
        assert err<1e-9
        rows.append(dict(z=z,Rb_Rh=[x.tolist() for x in vals],sum=vals[-1].sum(),max_change=err))
    obj=dict(units='CF CA TF nf a_s^3 dz, sigma0. Diagnostic raw LNF minus trace. Not a full-program benchmark.',
             quantity='coefficient of log(1/lambda) for s_ij>lambda, 0<z<1',cut=[1e-4,1e-6,1e-8,1e-10],
             samples=local(),Gauss_orders=[64,144,336],data=rows)
    (root/'results/ca3_shift.json').write_text(json.dumps(obj,indent=2)+'\n')
