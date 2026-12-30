"""Deterministic fixed-pt slice of the locally subtracted tree-level singlet interference."""
from pathlib import Path
import numpy as np
import json
try:
    from .singlet_eik import example,recoiled,soft
    from .singlet_eik_tree import Gs,real,weight
    from .singlet_eik_moment import insertion,C
except ImportError:
    from singlet_eik import example,recoiled,soft
    from singlet_eik_tree import Gs,real,weight
    from singlet_eik_moment import insertion,C

ROOT=Path(__file__).resolve().parents[1]
def quadrature(pt,m):
    """Partition the unit sphere into four sectors with azimuth-opposite pairs.
    Includes x(1-x)^2/2, kappa/32 excluded. C-parameter test on each event.
    """
    axes=pt[:,1:]/pt[:,:1]
    g=Gs(pt)*weight(pt,C)
    xg,wg=np.polynomial.legendre.leggauss(m)
    points=(xg+1)/2
    weights=wg/2
    total=np.zeros(4)
    vol=0.
    for i,n0 in enumerate(axes):
        a=np.cross(n0,np.eye(3)[np.argmin(np.abs(n0))])
        a/=np.linalg.norm(a)
        b=np.cross(n0,a)
        for u,wu in zip(points,weights):
            d=u*u
            for k in range(2*m):
                phi=np.pi*(k+.5)/m
                n=(1-2*d)*n0+2*np.sqrt(d*(1-d))*(np.cos(phi)*a+np.sin(phi)*b)
                den=(1-axes@n)/2
                h=1/np.sum((d/den)**2)
                wa=h*wu*2*u/(2*m)
                vol+=wa
                for x,wx in zip(points,weights):
                    p5=recoiled(pt,x,n)
                    f=real(p5)*weight(p5,C)-soft(p5)*g
                    total[i]+=wa*wx*x*(1-x)**2/2*f
    return {'order':m,'events':8*m**3,'angular_volume':float(vol),'RR_subtracted':float(total.sum()),
            'sectors':total.tolist(),'insertion':float(insertion(pt)*g),
            'conditional_total_before_RV_remainder':float(total.sum()+insertion(pt)*g)}

if __name__=='__main__':
    p=example()
    data={'scope':'C test on fixed mapped point. No kappa/32 or integration over four-body phase space. No finite RV remainder.',
          'pt':p.tolist(),'rows':[]}
    for m in (5,8,12,16):
        row=quadrature(p,m)
        print(row,flush=True)
        data['rows'].append(row)
        (ROOT/'results/singlet_eik_slice.json').write_text(json.dumps(data,indent=2)+'\n')
