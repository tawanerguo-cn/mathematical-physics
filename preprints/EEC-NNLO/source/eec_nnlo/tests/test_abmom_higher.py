"""Numerical orientation and direct moment checks, independent of symbolic integrations."""
from pathlib import Path
import numpy as np
import json,sys
from mpmath import mp
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
sys.path.insert(0,str(ROOT/'tests'))
import abmom as ab
from test_abmom import momenta
from abmom_series import coeff,finite
from abmom_spectral import finite as legendre

def proj(r,w):
    R=1-r*r
    g=r*r*w
    t=R+g
    k=mp.asinh(mp.sqrt(g/R))/mp.sqrt(t*g)
    v=k
    L=[]
    for j in range(2,6):
        v=(R**(1-j)+(2*j-3)*v)/(2*(j-1)*t)
        L.append(v)
    a,b,c,d=L
    q22=((4+R)*a-k-4*R*b)/(2*g)
    q13=(4*b-a-q22)/2
    q23=3*((2+R)*b-a-2*R*c)/(2*g)
    q33=3*(16*R**2*d-(32*R+12*R**2)*c+(16+24*R+R**2)*b-(12+2*R)*a+k)/(8*g*g)
    out=[]
    for n,t,u,v,s in ((2,q22,a,1/R,k),(3,q33,q23,q13,q22)):
        H=(t-2*u+v)/r**2
        diff=(s-v)/r**2
        out.append([(R*w)**n*h for h in (t,3*H-t,12*H+6*diff/w)])
    return out

def angles(a,b,r):
    y,n=momenta(a,b)
    s=np.array([a,b,1-a-b])
    c,w=np.polynomial.legendre.leggauss(96)
    phi=2*np.pi*np.arange(144)/144
    C,P=np.meshgrid(c,phi,indexing='ij')
    V=np.stack([np.sqrt(1-C*C)*np.cos(P),np.sqrt(1-C*C)*np.sin(P),C],axis=-1)
    d=V@n.T
    den=1+r*d
    R=1-r*r
    u=s*y/np.prod(y)
    z=R*u*den/den.prod(axis=-1,keepdims=True)
    pol=(3*d[:,:,:2]**2-1)@y[:2]**2
    with mp.workdps(50):
        array=np.array([proj(mp.mpf(r),mp.mpf(x)) for x in u],float)
    out=[]
    for j in (2,3):
        weight=(z**j*s).sum(axis=-1)
        obs=[np.sum(x.mean(axis=1)*w/2) for x in [weight,weight*pol]]
        Q,H,X=array[:,j-2,:].T
        ref=[s@Q,(s@H)*sum(y[:2]**2)+(s[:2]**2)@X[:2]]
        out.append(max(abs(np.array(obs)-ref)))
    return out

def direct(N,p,dps):
    with mp.workdps(dps):
        grid=list(ab.grid(N,p))
        kernel=[(w,m*q,m*t) for w,m in grid for q,t in [ab.decay(w)]]
        v=[mp.zero]*2
        for r,m in grid:
            i,a=ab.prod(r)
            pair=proj(r,mp.one)
            inner=[3*(i*(1-u)-a*y)/2 for u,y,_ in pair]
            for w,q,t in kernel:
                for j,(u,y,x) in enumerate(proj(r,w)):
                    f,g,_=pair[j]
                    inner[j]+=q*(i*(f-u)+a*(g-y))-a*t*x
            for j in range(2):v[j]+=m*r*r*inner[j]/6
        ref=[mp.mpf(d['decimal']) for d in json.loads((ROOT/'results/abmom_higher.json').read_text())]
        return [str(v[0]-ref[0]-ref[1]),str(v[1]-sum(ref))]

def test_ss_moments():
    pts=[(.11,.25),(.42,.39),(.84,.04),(.003,.98)]
    z=np.max([angles(*t,u) for t in pts for u in (.12,.43,.85)],axis=0)
    assert max(z)<5e-12,z
    t=direct(16,4,68)
    assert max(abs(float(x)) for x in t)<5e-9,t
    js=json.loads((ROOT/'results/abmom_series.json').read_text())
    with mp.workdps(54):
        want=js['truncations']['25']['series']
        got=list(finite(coeff(25)))[-1][1]
        assert max(abs(a-mp.mpf(b)) for a,b in zip(got,want))<1e-38
        err=js['truncations']['150']['minus_GPL']
        assert max(abs(float(v)) for v in err)<4.8e-8
    spec=json.loads((ROOT/'results/abmom_spectral.json').read_text())['residue_cut']
    with mp.workdps(60):
        want=spec['32']['raw']
        got=list(legendre(32))[-1][1]
        assert max(abs(a-mp.mpf(b)) for a,b in zip(got,want))<1e-44
        assert max(abs(float(v)) for v in spec['1024']['smooth_minus_GPL'])<1.18e-23
    return list(z),t

if __name__=='__main__':
    z,t=test_ss_moments()
    out=dict(angle_abs=z,direct_16=t)
    print(out,flush=True)
    for n,p,dps in ((32,5,100),(48,6,138)):
        t=direct(n,p,dps)
        out[f'direct_{n}']=t
        print(n,t,flush=True)
    (ROOT/'results/abmom_higher_checks.json').write_text(json.dumps(out,indent=2))
