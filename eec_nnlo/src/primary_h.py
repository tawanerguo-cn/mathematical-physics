"""Dispersive primary finite BDK remainder. PP or PS only, u plus on [0,1]."""
import numpy as np
from abrr_tree import dot,ROOT
from abrr_virt import bdk
from abrr_virt_check import transition
from scipy.stats import qmc
from scipy.special import roots_legendre
import json
b=2/3

def phase(t,r,z,lam,phi,mix):
    D=1-z*t
    A=1-t
    m=A*(1-r)
    h=np.sqrt(z*(1-z))
    a=t[:,None]*np.stack(np.broadcast_arrays(np.ones_like(t),2*h,0,1-2*z),axis=1)/2
    p=(A*r/D)[:,None]*np.array([1,0,0,1])/2
    R=np.array([1.,0.,0.,0.])-a-p
    w=-t*h/D
    x=np.cos(phi)
    d=(lam[:,None]*R+((1-2*lam)*m/(2*D))[:,None]*np.array([1,0,0,1])
        +np.sqrt(m*lam*(1-lam))[:,None]*np.stack([w*x,x,np.sin(phi),w*x],axis=1))
    return np.stack([a,R-d,p,d] if mix else [a,p,R-d,d],axis=1)

def endpoint(t,r,z,mix):
    A=1-t
    D=1-z*t
    U=A*z*t/D;V=(1-z)*t/D
    S,B=(V,U) if mix else (U,V)
    F=(A/B+B/A+2*S/(A*B))
    B0=F*b*(1.5*(r*r+(1-r)**2) if mix else 1)
    return np.stack([B0,B0*transition(S,A,B)],axis=1)

def cut(t,r,z,lam,phi,mix):
    p=phase(t,r,z,lam,phi,mix)
    T,H=bdk(p)
    u=(1-t)*(r*lam if mix else (1-r))
    return np.stack([T,H],axis=1)*(u/16)[:,None]

def projected(t,r,z,lam,phi,mix):
    if mix:
        # even-in-cosine and orthogonal-axis average: remove spin-two endpoint
        return sum(cut(t,r,z,lam,phi+a,mix) for a in (0,np.pi/2,np.pi,1.5*np.pi))/4
    # the transverse polarization trace is quadratic in the daughter direction
    a=t*0+(1-1/np.sqrt(3))/2
    return sum(cut(t,r,z,a,t*0+f,mix) for f in (np.pi/4,3*np.pi/4))/2

def pp(t,l,z):
    A=1-t;D=1-z*t
    J=(t*t*A*A/(2*D**3))[:,None]
    r=1-l
    old=endpoint(t,r,z,False)
    new=projected(t,r,z,None,None,False)*r[:,None]**2
    return J*((new-old)/l[:,None]+old*(np.log(A)-5/3)[:,None])

def ps(t,r,l,h,z):
    A=1-t;D=1-z*t
    J=(2*r*t*t*A*A/D**3)[:,None]
    old=endpoint(t,r,z,True)
    new=projected(t,r,z,l,h,True)
    return J*((new-old)/l[:,None]+old*(np.log(A*r)-5/3)[:,None])

def mapped(v,z,mix,adapt=True):
    t,s=v.T[:2]
    r=v[:,2] if mix else t*0+1
    A=1-t;D=1-z*t
    U=A*z*t/D;V=(1-z)*t/D
    J=(t*t*A*A/(2*D**3))[:,None]
    if mix:J*=4*r[:,None]
    old=endpoint(t,r,z,mix)
    if adapt:
        f=U/(V+A*r/D) if mix else V*D/A
        # For PP the change in B=V+A*lambda/D sets the mass scale.
        a=s**1.5
        f=np.minimum(f,1)
        d=(1-a)+f*a
        l=f*a/d
        jac=1.5/(s*d)
    else:
        l=s*s
        jac=2/s
    contact=old*(np.log(A*r)-5/3)[:,None]
    if mix:new=projected(t,r,z,l,v[:,3]*np.pi/4,True)
    else:new=projected(t,1-l,z,None,None,False)*(1-l[:,None])**2
    return np.column_stack([J*((new-old)*jac[:,None]+contact),J*old])

def smooth(v,z,mix,scheme=1):
    # energy map and spectral subtraction over the whole unit interval
    a,s=v.T[:2]
    w=-np.log1p(-z)
    t=-np.expm1(-w*a)/z
    A=1-t;D=1-z*t
    U=A*z*t/D;V=(1-z)*t/D
    r=v[:,2] if mix else t*0+1
    J=(w*D/z*t*t*A*A/(2*D**3))[:,None]
    if mix:J*=4*r[:,None]
    old=endpoint(t,r,z,mix)
    f=U/(V+A*r/D) if mix else V*D/A
    if scheme==1:
        f=np.minimum(f,.99)
        a=s**1.5;d=1-a+f*a
        l=f*a/d
        jac=1.5/(s*d)
        add=np.log(f)/(1-f)
        damp=(1-a)[:,None]
    elif scheme==2:
        # smooth damping 1/(1+lambda/f) with an independent lambda map
        f=np.minimum(f,1.)
        g=np.sqrt(f)
        a=s**2;d=1-a+g*a
        l=g*a/d
        jac=2/(s*d)
        damp=(f/(f+l))[:,None]
        add=np.log(f/(1+f))
    else:raise ValueError('unknown scheme')
    contact=old*(np.log(A*r)-5/3+add)[:,None]
    if mix:new=projected(t,r,z,l,v[:,3]*np.pi/4,True)
    else:new=projected(t,1-l,z,None,None,False)*(1-l[:,None])**2
    return np.column_stack([J*((new-old*damp)*jac[:,None]+contact),J*old])

def blocks(v,z,mix,scheme):
    r=np.concatenate([smooth(a,z,mix,scheme) for a in np.array_split(v,(len(v)+511)//512)])
    if not np.all(np.isfinite(r)):raise ValueError('event singular, no samples are dropped')
    return r

def ppquad(z,n,scheme):
    t,w=roots_legendre(n)
    t=(1+t)/2;w=w/2
    v=np.array(np.meshgrid(t,t)).reshape(2,-1).T
    return np.outer(w,w).ravel()@blocks(v,z,False,scheme)

def point(pair):
    from eec import leading_nf
    import time
    start=time.perf_counter()
    i,z=pair
    a=leading_nf(z,digits=16)
    rows=dict(z=z,PP=[],PS=[],Bpp=float(a['pp'][1]),Bps=float(a['ps'][1]))
    for n,k in [(56,1),(96,2),(136,1)]:
        vals=ppquad(z,n,k)
        rows['PP'].append(dict(n=n,scheme=k,mean=vals.tolist()))
    print(z,'PP',rows['PP'][-1]['mean'],time.perf_counter()-start,flush=True)
    for k,power in [(1,13),(2,12)]:
        seed=832117+100*i+30*k
        sam=[]
        for j in range(12):
            v=qmc.Sobol(4,seed=seed+j).random_base2(power)
            sam.append(blocks(v,z,True,k).mean(0))
        mean=np.mean(sam,0)
        se=np.std(sam,axis=0,ddof=1)/np.sqrt(len(sam))
        rows['PS'].append(dict(scheme=k,power=power,seed=seed,mean=mean.tolist(),se=se.tolist(),
            born_pull=(mean[0]-rows['Bps'])/se[0],samples=np.array(sam).tolist()))
        print(z,'PS',mean,se,time.perf_counter()-start,flush=True)
    p,q=rows['PS']
    rows['Hps_pull']=(p['mean'][1]-q['mean'][1])/np.hypot(p['se'][1],q['se'][1])
    rows['PP_grid']=abs(rows['PP'][-1]['mean'][1]-rows['PP'][-2]['mean'][1])
    rows['finite_PP_PS']=1.5*(rows['Bpp']+rows['Bps'])+rows['PP'][-1]['mean'][1]+p['mean'][1]
    d=ROOT/'build'
    d.mkdir(exist_ok=True)
    (d/f'H_{i}.json').write_text(json.dumps(rows,indent=2,allow_nan=False)+'\n')
    return rows
def run(workers=5):
    from multiprocessing import Pool
    zs=list(map(float,(ROOT/'data/nine_z.txt').read_text().split()))
    with Pool(workers) as pool:
        rows=pool.map(point,enumerate(zs))
    summary=dict(columns=['B_f sector control','H with vacuum-polarization plus and local piece',
      'b times LO of sector','b times massless H of sector'],coupling='mu=Q, CF^2 T_F nf removed',
      definition='finite_PP_PS includes H+1.5B with external-line MSbar mass subtraction; RR-A and other matched cuts NOT included',
      points=rows)
    (ROOT/'results/primary_h.json').write_text(json.dumps(summary,indent=2,allow_nan=False)+'\n')
    print('max Hps pull',max(abs(a['Hps_pull']) for a in rows))
if __name__=='__main__':
    import sys
    run(int(sys.argv[1]) if len(sys.argv)>1 else 5)
