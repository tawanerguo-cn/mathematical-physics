"""Independent Laurent extraction before energy integration for the A2 S_La test row."""
from scipy.special import spence, roots_legendre
import numpy as np
from v7ward_laurent import ROOT,json,GRID

def local(z,order=120):
    # Gauss with endpoint flattening x=sin^4(theta)/(sin^4(theta)+cos^4(theta)), then w=(1-y)/(1-zy).
    s,b=roots_legendre(order)
    arg=np.pi*(1+s)/4
    sn=np.sin(arg);cs=np.cos(arg);q=sn**4+cs**4
    u=sn**4/q;v=cs**4/q
    wt=b*np.pi*(sn*cs)**3/q**2
    a=u[:,None];abar=v[:,None]
    w=v/(1-z*u);wbar=(1-z)*u/(1-z*u)
    jac=(1-z)/(1-z*u)**2
    r=wbar+w*abar
    B=a*(1-z*w)/(1-z*w*a)
    D=1/B
    ln=np.log
    L=ln(z)+3*ln(1-z)+2*ln(a)+2*ln(abar)+4*ln(w)+2*ln(wbar)-4*ln(1-z*w)-13/6
    g0=D+1/3
    g1=(2*D-2/3)*ln(B)-D*ln(a)
    g2=2/3*np.pi**2/6+(2*ln(B)**2+4*spence(B))*D-4/3*(2*spence(B)+ln(B)**2/2)
    g2+=-ln(a)**2*D/2+(2*D-2/3)*(spence(D)-spence(a*D))
    base=3*z/8 * a**3 * (w*wbar)**3 / r * (1-z*w)**-4*jac*wt*wt[:,None]
    return np.array([np.sum(base*x) for x in (g0,-g1-L*g0,g2+L*g1+(L*L/2+79/72-11*np.pi**2/12)*g0)])

def run():
    data=json.loads((ROOT/'results/v7ward_laurent.json').read_text())
    rows=[]
    for k in GRID:
        ref=[float(data['fine']['laurent'][k][str(i)]) for i in (-2,-1,0)]
        vals=[local(float(k),order) for order in (48,96,192)]
        diffs=[(v/ref-1).tolist() for v in vals]
        print(k,ref,diffs[-1])
        rows.append(dict(z=k,values=[v.tolist()for v in vals],relative_differences=diffs))
    (ROOT/'results/v7ward_local.json').write_text(json.dumps(dict(orders=[48,96,192],coefficients=[-2,-1,0],rows=rows),indent=2)+'\n')

if __name__=='__main__':run()
