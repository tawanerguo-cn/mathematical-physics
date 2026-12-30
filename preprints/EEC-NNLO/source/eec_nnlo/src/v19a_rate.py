"""Strict rational power margins and DAK transverse bounds in the common cut proof."""
from fractions import Fraction as F
from pathlib import Path
import numpy as np,json
ROOT=Path(__file__).resolve().parents[1]
def power():
    r=F(11,10);q=r/(r-1);a=F(99,200);alpha=F(1,5);e=F(1,1000)
    g=a/q
    out=dict(uv=1-r*(1-alpha/2),k=1-r*(1+3*alpha)/2-(r-1),
             angle=2-r*(1+alpha),azimuth=1-2*a,endpoint=1-3*a/2,
             spectator=1-2*a,soft=(g-e)/2-F(1,46))
    assert all(x>0 for x in out.values())
    return {k:str(v)for k,v in out.items()}
def check():
    from scipy.stats import qmc
    u,t,c,y=qmc.Sobol(4,seed=191822).random_base2(14).astype(np.longdouble).T
    xi=u*(1-1e-4)+.00005
    p=t*(1-t);w=1-xi;b=1-t
    rho=np.sqrt(1+4*p**2*xi**2/w)
    A=(1+rho-2*b*b*xi)/(2*(1-b*xi))
    C=(1-rho-2*b*t*xi)/(2*(1-t*xi))
    h=A*t+C*(1-t)
    assert np.all(A>=1) and np.all(C<=0)
    d=np.sqrt(h*(1-h))
    er=np.max(abs(h*(1-h)-p*w*(A-C)**2))
    # Independent reconstruction of polar angles from scalar products s_Ii and s_Ik.
    sa=2*np.sqrt(c*(1-c));ca=1-2*c
    cos=np.cos(2*np.pi*y)
    for f,e,factor in [(b*xi*t+C*w,1-b*xi,b),(A*w+b*b*xi,1-t*xi,t)]:
        pol=1-2*f/e
        sin=np.sqrt(np.clip(1-pol**2,0,1))
        exact=e*(1-pol*ca-sin*sa*cos)/2
        lower=xi*factor*np.sqrt(p*w)*sa*(1-cos)
        assert np.all(exact+1e-10>=lower)
    assert er<1e-14
    return dict(strict_margins=power(),points=len(t),worst=float(er))
if __name__=='__main__':
    d=check();print(d)
    (ROOT/'results/v19a_rate.json').write_text(json.dumps(d)+'\n')
