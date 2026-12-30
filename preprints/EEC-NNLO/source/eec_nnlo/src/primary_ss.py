"""Ordered Q Qbar detectors in the primary emission topology of CF^2 Tf nf.
All positive parent virtualities integrated at fixed nonzero lab angle.
"""
from pathlib import Path
from scipy.stats import qmc
import numpy as np
import json
from primary_sub import antenna,born,p2
from abrr_virt import remainder
from nlo_ss import components
ROOT=Path(__file__).resolve().parents[1]

def phase(v,z,flat=True):
    # measured t=K(1+h)/2,y=K(1-h)/2
    if not np.all((0<z)&(z<1)):raise ValueError('open z')
    k0,h,tc,b=v.T[:4]
    d=z*(1-h*h)
    r=np.sqrt(1-d)
    kmax=2/(1+r)
    K=kmax*k0
    u=K**2*d/4
    S=(1-k0)*(1-k0*(1-r)/(1+r))
    E=K*.5
    k=E*r
    cc=tc*2-1
    fac=1
    if flat:
        y=np.log1p(r)-.5*np.log(d)
        f=np.tanh(cc*y)
        fac=y*(1-f*f)/r
        cc=f/r
    st=np.sqrt((1-cc)*(1+cc))
    zero=np.zeros_like(r)
    arr=lambda *x:np.stack(x,axis=1)
    p=arr(1-E-k*cc,np.sqrt(S)*st,zero,(1-E)*cc-k)/2
    pb=arr(1-E+k*cc,-np.sqrt(S)*st,zero,-(1-E)*cc-k)/2
    mu=h/r
    sn=np.sqrt((1-z)*(1-h*h))/r
    rad=np.sqrt(u)*sn
    l=arr(E+k*mu,rad*np.cos(2*np.pi*b),rad*np.sin(2*np.pi*b),k+E*mu)/2
    lb=arr(E,zero,zero,k)-l
    j=fac*kmax*K*(u/z)**2/2
    return np.stack((p,pb,l,lb),axis=1),j,(S,k,E,cc,st,u)

def five(p,a,x,y,ang):
    S,k,E,ct,st,u=a
    p1,p2,p3,p4=p.transpose(1,0,2)
    l=(1-x-y)/(1-x)
    g=y/(1-x)
    r=np.sqrt(S*x*l*g)
    s,c=r*np.sin(2*np.pi*ang),r*np.cos(2*np.pi*ang)
    t=np.stack((k*st*c/np.sqrt(S),ct*c,s,-(1-E)*st*c/np.sqrt(S)),axis=1)
    return np.stack((l[:,None]*p1+(x*g)[:,None]*p2+t,(1-x[:,None])*p2,p3,p4,
                     g[:,None]*p1+(x*l)[:,None]*p2-t),axis=1)

def integrand(v,z,real=True,flat=True,sector=True):
    p4,j,a=phase(v,z,flat)
    if not real:return j*remainder(p4)/16
    S,k,E,ct,st,u=a
    rho,beta,angle=v.T[4:7]
    x=rho*beta*(.5 if sector else 1)
    y=rho-x
    B=born(p4)
    def R(phi):
        p5=five(p4,a,x,y,phi)
        return p2(p5,S,x,y,u)
    raw=.5*(R(angle)+R((angle+.5)%1))
    return np.array((j*rho/32*(S*raw-2*antenna(x,y)*B),1.5*j*B/16)).T

def estimate(z,rpow=14,hpow=11,reps=8,seed=130011,flat=True,sector=True):
    sam=[]
    for rep in range(reps):
        row=[]
        for real,n,d in [(True,rpow,7),(False,hpow,4)]:
            v=qmc.Sobol(d,seed=seed+2*rep+int(real)).random_base2(n)
            arr=np.concatenate([integrand(t,z,real,flat,sector) for t in np.array_split(v,2**max(0,n-(12 if real else 10)))])
            if not np.all(np.isfinite(arr)):raise ValueError('nonfinite sample, no veto permitted')
            row+=np.atleast_1d(arr.mean(0)).tolist()
        rem,check,H=row
        control=1.5*float(components(z)[0])
        sam.append([rem,check,H,rem+H+control])
    obs=np.mean(sam,axis=0);se=np.std(sam,axis=0,ddof=1)/np.sqrt(reps)
    return dict(z=z,seed=seed,rpow=rpow,hpow=hpow,reps=reps,flat=flat,sector=sector,integrated_born=control,
                mean=obs.tolist(),se=se.tolist(),samples=sam)
if __name__=='__main__':
    import sys,time
    start=time.perf_counter()
    quick='--pilot' in sys.argv
    name='primary_ss_pilot' if quick else 'primary_ss'
    data=dict(columns=['RR-A','3Bss/2 control','RV hard','RR-A + RV hard + analytic 3Bss/2'],entries=[])
    for i,x in enumerate((ROOT/'data/nine_z.txt').read_text().split()):
        e=estimate(float(x),*( (12,10,6,4115+i*100,False,False) if quick else (15,12,12,181155+i*100,True,True) ))
        data['entries'].append(e)
        print(x,e['mean'],e['se'],time.perf_counter()-start,flush=True)
        (ROOT/'results'/(name+'.json')).write_text(json.dumps(data,indent=2)+'\n')
