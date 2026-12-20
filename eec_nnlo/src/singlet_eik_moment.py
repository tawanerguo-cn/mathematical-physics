"""Finite, scheme-dependent subset of kappa at third order. Not a physical total.
Eight-dimensional scrambled-Sobol trial with C-parameter weight 6 z (1-z).
"""
import numpy as np
from scipy.stats import qmc
from scipy.special import spence
from pathlib import Path
import argparse,json
try:
    from .singlet_eik import UNIT,DIPOLES,dot,recoiled,soft
    from .singlet_eik_tree import Gs,real,weight
except ImportError:
    from singlet_eik import UNIT,DIPOLES,dot,recoiled,soft
    from singlet_eik_tree import Gs,real,weight

ROOT=Path(__file__).resolve().parents[1]

def direction(a,b):
    return np.array([2*np.sqrt(a*(1-a))*np.cos(2*np.pi*b),2*np.sqrt(a*(1-a))*np.sin(2*np.pi*b),2*a-1])

def four_body(v):
    """Return pt and jacobian for dx1 dx2 du dOmega/(4 pi), all labels fixed."""
    t,y,l,a,b=v
    width=min(t*y,(1-t)*(1-y))
    u=max(0.,1-t-y)+l*width
    z=1-(1-l)*width/(t*y)
    p1=t/2*np.array([1.,0.,0.,1.])
    p2=y/2*np.array([1.,2*np.sqrt(z*(1-z)),0.,1-2*z])
    k=UNIT-p1-p2
    n=direction(a,b)
    m=np.sqrt(u)
    proj=k[1:]@n
    p3=np.r_[k[0]+proj,m*n+k[1:]*(1+proj/(m+k[0]))]/2
    return np.asarray([p1,p2,p3,k-p3]),width

def insertion(pt):
    # Scale-independent sum of integrated RR and Catani I, no RV remainder.
    val=0.
    for i,j,sign in DIPOLES:
        s=2*dot(pt[i],pt[j])
        z=s/(4*pt[i,0]*pt[j,0])
        # scipy.special.spence(z)=Li2(1-z)
        val+=sign*(13/3*np.log(s)+np.log(s)**2-np.log(z)**2-2*spence(z))
    return val

def C(z):return 6*z*(1-z)
def estimator(v):
    pt,jac=four_body(v[:5])
    x=v[5]
    p5=recoiled(pt,x,direction(*v[6:]))
    g=Gs(pt)*weight(pt,C)
    rr=x*(1-x)**2/2*(real(p5)*weight(p5,C)-soft(p5)*g)
    unresolved=g*insertion(pt)
    return np.array([jac,jac*rr/32,jac*unresolved/32,jac*(rr+unresolved)/32])

def run(m=10,n=8,seed=51312):
    if m<4 or n<2:raise ValueError('require m>=4 and n>=2')
    values=[]
    for rep in range(n):
        points=qmc.Sobol(8,scramble=True,seed=seed+rep).random_base2(m)
        rows=np.asarray([estimator(v) for v in points])
        if not np.isfinite(rows).all(): raise ArithmeticError('nonfinite phase point')
        values.append(rows)
        print('shift',rep,'mean',rows.mean(axis=0),flush=True)
    v=np.asarray(values)
    out={'seed_first':seed,'shifts':n,'base2_exponent':m,'method':'scrambled scipy Sobol, separate seeds seed_first + replicate',
         'columns':['phase_volume_expected_1/12','subtracted_RR','integrated_soft_plus_Catani_I','sum'],
         'scope':'C-parameter moment of the qqQQg RR counterevent and its integrated insertion plus Catani I, divided by kappa. Missing RV remainder and other cuts. Standard errors across scrambles only.',
         'runs':[]}
    for j in range(m-3,m+1):
        means=v[:,:2**j,:].mean(axis=1)
        row={'n_per_shift':2**j,'mean':means.mean(axis=0).tolist(),'stderr':(means.std(axis=0,ddof=1)/np.sqrt(n)).tolist(),
             'per_shift':means.tolist(),'max_abs':np.abs(v[:,:2**j,:]).max(axis=(0,1)).tolist()}
        out['runs'].append(row)
        print(j,row['mean'],row['stderr'],flush=True)
    (ROOT/'results/singlet_eik_moment.json').write_text(json.dumps(out,indent=2)+'\n')

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--power',type=int,default=10)
    p.add_argument('--shifts',type=int,default=8)
    p.add_argument('--seed',type=int,default=51312)
    args=p.parse_args()
    run(args.power,args.shifts,args.seed)
