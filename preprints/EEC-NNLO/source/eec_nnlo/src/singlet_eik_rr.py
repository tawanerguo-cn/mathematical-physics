"""Low-variance maps and direct tree-level integration of subtracted RR only."""
from pathlib import Path
import argparse,json
import numpy as np
from scipy.stats import qmc
import singlet_born as born
from singlet_eik import recoiled,soft
from singlet_eik_tree import real,weight
from singlet_eik_moment import C

ROOT=Path(__file__).resolve().parents[1]

def draw(v):
    a,b,r,s,f,x,h,y=v
    if a+b>1:a,b=1-a,1-b
    p=np.sqrt((1-a-b)*(1+a+b)*(1-a+b)*(1+a-b))/2
    E=(1+a*a-b*b)/2
    F=1-E
    c=2*r-1;d=2*s-1
    u=a*np.sqrt(r*(1-r))
    t=b*np.sqrt(s*(1-s))
    phi=2*np.pi*f
    j=t*np.cos(phi);k=t*np.sin(phi)
    pts=np.array([[(E+p*c)/2,u,0,(p+E*c)/2],
                  [(E-p*c)/2,-u,0,(p-E*c)/2],
                  [(F+p*d)/2,j,k,-(p+F*d)/2],
                  [(F-p*d)/2,-j,-k,-(p-F*d)/2]])
    jac=4*a*b*p
    dirs=pts[:,1:]/pts[:,:1]
    i=int(4*h)
    n=dirs[i]
    e=np.cross(n,np.eye(3)[np.argmin(abs(n))])
    e/=np.linalg.norm(e)
    z=(4*h-i)**2
    gl=n*(1-2*z)+2*np.sqrt(z*(1-z))*(np.cos(2*np.pi*y)*e+np.sin(2*np.pi*y)*np.cross(n,e))
    invrho=8/np.sum(2/np.linalg.norm(dirs-gl,axis=1))
    return pts,jac,x*x,gl,2*x*invrho

def estimator(v):
    pt,jac,x,n,w=draw(v)
    p=recoiled(pt,x,n)
    g=born.Gs(*born.invariants(pt))
    f=real(p)
    e=soft(p)*g
    j=jac*w*x*(1-x)**2/64
    return [jac,j*(f-e),j*(f*weight(p,C)-e*weight(pt,C))]

def run(m=10,n=8,seed=17542):
    data={'seed':seed,'columns':['phase_volume','RR_inclusive','RR_C'],'scope':'Subtracted RR only, stripped kappa. No integrated soft. Scrambled Sobol.',
          'power':m,'rows':[]}
    for rep in range(n):
        z=qmc.Sobol(8,scramble=True,seed=seed+rep).random_base2(m)
        a=np.asarray([estimator(v) for v in z])
        assert np.isfinite(a).all()
        data['rows'].append(dict(mean=a.mean(axis=0).tolist(),max_abs=np.abs(a).max(axis=0).tolist()))
        means=np.array([q['mean'] for q in data['rows']])
        data['average']=means.mean(axis=0).tolist()
        data['shifts']=rep+1
        if rep:data['stderr']=(means.std(axis=0,ddof=1)/np.sqrt(rep+1)).tolist()
        print(rep,means[-1],data['average'],data.get('stderr'),flush=True)
        (ROOT/'results/singlet_eik_rr.json').write_text(json.dumps(data,indent=2)+'\n')

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--power',type=int,default=10)
    p.add_argument('--shifts',type=int,default=8)
    p.add_argument('--seed',type=int,default=17542)
    a=p.parse_args()
    run(a.power,a.shifts,a.seed)
