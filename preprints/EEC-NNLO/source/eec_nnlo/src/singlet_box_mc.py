"""Batch evaluation of singlet_box plus independent randomized Sobol checks."""
import numpy as np
from scipy.special import spence
from scipy.stats import qmc
import singlet_box as scalar
from singlet_rv import angles,L0,L1,tri
from singlet_rv_mc import four
import sys,time,json
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
from importlib.util import spec_from_file_location,module_from_spec
ROOT=Path(__file__).resolve().parents[1]

# Reuse just the rational spinor algebra in a private module namespace. The
# public scalar module and mpmath context stay untouched.
spec=spec_from_file_location('_batch',ROOT/'src/singlet_box.py')
box=module_from_spec(spec)
spec.loader.exec_module(box)
box.triangle=tri
box.L0=lambda r:L0(r,1.)
box.L1=lambda r:L1(r,1.)
box.easy=lambda s,t,v,w: (-spence(v/s)-spence(v/t)-spence(w/s)-spence(w/t)
                           +spence(v*w/(s*t))-np.log(s/t)**2/2)
box.hard=lambda s,t,v,w,I: (-spence(v/t)-spence(w/t)-np.log(s/t)**2/2+
        np.log(s/v)*np.log(s/w)/2+((s-v-w)/2+v*w/t)*I)
box.mp=np

def batch(p,axes=np.eye(3)):
    """p has shape (N,4,4), order q qbar g g, q rest frame, Q=1."""
    k=object.__new__(box.K)
    k.a,k.b,k.s=({(i+1,j+1):m[i,j] for i in range(6) for j in range(6)}
                 for m in angles(p,axes))
    out=0
    for hel in ('++','--','+-','-+'):
        out+=(box.tree(k,hel).conj()*box.F(k,hel)).real.reshape(-1,6).sum(axis=-1)
    return out/16

def gluon_first(v,r=1.5,s=1.5):
    x,y,w,a,phi=v
    j=np.ones_like(x)
    def transform(q,p):
        t=2*np.minimum(q,1-q)
        j[:]*=p*t**(p-1)
        return np.where(q<.5,t**p/2,1-t**p/2)
    x=transform(x,r)
    y=transform(y,r)
    j*=s*w**(s-1)
    w=w**s
    width=np.minimum(x*y,(1-x)*(1-y))
    u=np.maximum(0,1-x-y)+w*width
    z=1-(1-w)*width/(x*y)
    j*=width
    p,j=oriented(x,y,z,u,a,phi,j,False)
    return p[:,[2,3,0,1]],j

def oriented(x,y,z,u,a,phi,j,mixed):
    g=np.stack((x,0*x,0*x,x),axis=1)/2
    h=np.stack((y,2*y*np.sqrt(z*(1-z)),0*y,y*(1-2*z)),axis=1)/2
    k=np.array([1.,0.,0.,0.])-g-h
    U=np.sqrt(u)
    kg=k[:,1:]
    def direction(q):
        b=q[:,0]
        v=q[:,1:]
        r=(v*kg).sum(axis=1)
        n=U[:,None]*v-kg*(b-r/(k[:,0]+U))[:,None]
        return n/np.linalg.norm(n,axis=1)[:,None]
    n,m=direction(g),direction(h)
    if mixed: n,m=(np.where((phi<.5)[:,None],n,m),np.where((phi<.5)[:,None],m,n))
    e=np.column_stack((-n[:,2],0*x,n[:,0]))
    az=2*np.pi*(np.mod(2*phi,1) if mixed else phi)
    delta=np.pi*a
    vec=n*np.cos(delta)[:,None]+e*(np.sin(delta)*np.cos(az))[:,None]
    vec[:,1]=np.sin(delta)*np.sin(az)
    A=np.sin(delta)
    B=np.linalg.norm(np.cross(vec,m),axis=1)
    j*=np.pi*A*B/(A+B)
    r=(kg*vec).sum(axis=1)
    p1=np.column_stack([k[:,0]+r,vec*U[:,None]+kg*(1+r/(U+k[:,0]))[:,None]])/2
    return np.stack([g,h,p1,k-p1],axis=1),j


def shifted(v,z,R=1.8):
    x,y,a,phi=v
    j=R**2*((1-x)*(1-y))**(R-1)
    x=1-(1-x)**R
    r=1-(1-y)**R
    y=r*(1-x)/(1-z*x)
    j*= (x*y)**2/2*(1-x)/(1-z*x)
    u=(1-x)*(1-r)
    return oriented(x,y,z,u,a,phi,j,True)

def integrand(v,z=None,uniform=False):
    p,j=four(v,z) if uniform else (gluon_first(v) if z is None else shifted(v,z))
    h=batch(p)
    if z is not None:
        g=batch(p[:,[0,2,1,3]])
        f=batch(p[:,[2,3,0,1]])
        return j[:,None]*np.column_stack([h,4*g,f,h+4*g+f])
    weight=0
    for i in range(4):
        for k in range(i+1,4):
            x,y=p[:,i],p[:,k]
            s=2*(x[:,0]*y[:,0]-(x[:,1:]*y[:,1:]).sum(axis=1))
            weight+=3*s*(1-s/(4*x[:,0]*y[:,0]))
    return j[:,None]*np.column_stack([np.ones_like(h),h,weight*h])

def once(pair):
    seed,n,z,uniform=pair
    seq=qmc.Sobol(5 if z is None else 4,scramble=True,seed=seed).random_base2(n)
    vals=np.concatenate([integrand(s.T,z,uniform) for s in np.array_split(seq,max(1,2**(n-10)))])
    if not np.isfinite(vals).all():raise ArithmeticError('invalid phase point')
    return np.stack([vals[:2**k].mean(axis=0) for k in range(n-2,n+1)]+[np.max(abs(vals),axis=0)])

def run(n=12,count=8,angular=False,workers=2,uniform=False):
    start=time.time()
    seed0=56108 if uniform else (81253 if angular else 67109)
    out={'maxpower':n,'replicates':count,'seed0':seed0,'scheme':'stripped kappa, Q^2=1, qqbgg RV only',
      'columns':(['qqbar','qg','gg','total'] if angular else ['volume','inclusive','Cpar']),'evaluations':{}}
    with ProcessPoolExecutor(workers) as pool:
        for z in ([float(z) for z in (ROOT/'data/nine_z.txt').read_text().split()] if angular else [None]):
            res=np.stack(list(pool.map(once,[(seed0+i,n,z,uniform) for i in range(count)])))
            rows=[]
            for l in range(3):
                a=res[:,l,:]
                rows.append(dict(power=n-2+l,mean=a.mean(axis=0).tolist(),se=(a.std(axis=0,ddof=1)/np.sqrt(count)).tolist()))
            out['evaluations'][str(z)]={'stages':rows,'per_seed':res[:,-2,:].tolist(),'max_abs':res[:,-1,:].max(axis=0).tolist()}
            print(z,rows[-1],time.time()-start,flush=True)
            file='singlet_box_angles.json' if angular else 'singlet_box_moments.json'
            if uniform:file='singlet_box_angles_uniform.json' if angular else 'singlet_box_pilot.json'
            (ROOT/'results'/file).write_text(json.dumps(out,indent=2))


def stability():
    """Compare high-precision scalar spinors against a fixed double-precision pilot."""
    from mpmath import mp
    report=[]
    for z,seq in ((None,qmc.Sobol(5,scramble=True,seed=67109).random_base2(12)),
                  (.01,qmc.Sobol(4,scramble=True,seed=81253).random_base2(12)),
                  (.99,qmc.Sobol(4,scramble=True,seed=81253).random_base2(12))):
        p,j=gluon_first(seq.T) if z is None else shifted(seq.T,z)
        inds=[[0,1,2,3]] if z is None else [[0,1,2,3],[0,2,1,3],[2,3,0,1]]
        for order in inds:
            g=p[:,order]
            b=batch(g)
            p1,p2,g1,g2=g.transpose(1,0,2)
            invariant=lambda x,y: 2*(x[:,0]*y[:,0]-(x[:,1:]*y[:,1:]).sum(axis=1))
            a,c=invariant(p1,p2),invariant(g1,g2)
            D=(1-a-c)**2-4*a*c
            # |<3|(1+2)|4]|^2 = (x3-s34)(x4-s34)-s12 s34.
            hh=(2*g1[:,0]-c)*(2*g2[:,0]-c)-a*c
            for mode,u in [('s34',c),('D',D),('H2',hh),('weight',-abs(b*j))]:
                i=int(u.argmin())
                with mp.workdps(50):
                    actual=scalar.kernel(scalar.event(g[i,:3,1:]))
                    report.append(dict(z=z,order=order,mode=mode,index=i,scalar=float(actual),vectorized=b[i],
                         scale_difference=float(abs(b[i]-actual)/(1+abs(actual))),
                         weighted_shift=float(j[i]*abs(b[i]-actual))))
    file=ROOT/'results/singlet_box_stability.json'
    file.write_text(json.dumps(report,indent=2)+'\n')
    print('max weighted shift',max(row['weighted_shift'] for row in report))
    print('max shift / (1+abs)',max(row['scale_difference'] for row in report))
    return report



def _audit_one(info):
    """Revisit the largest Jacobian-weighted inverse denominator powers."""
    z,seed,power=info
    seq=qmc.Sobol(5 if z is None else 4,scramble=True,seed=seed).random_base2(power)
    p,j=gluon_first(seq.T) if z is None else shifted(seq.T,z)
    orders=[[0,1,2,3]] if z is None else [[0,1,2,3],[0,2,1,3],[2,3,0,1]]
    rows=[]
    for ix,idx in enumerate(orders):
        u=p[:,idx]
        p1,p2,g1,g2=u.transpose(1,0,2)
        inv=lambda x,y:2*(x[:,0]*y[:,0]-(x[:,1:]*y[:,1:]).sum(axis=1))
        a,c=inv(p1,p2),inv(g1,g2)
        d=(1-a-c)**2-4*a*c
        h=(2*g1[:,0]-c)*(2*g2[:,0]-c)-a*c
        level=1.e-15*j/(np.minimum.reduce([c*c,d*d,h*h])+1.e-70)
        selected=np.flatnonzero(level>1.e-3)
        if not len(selected):continue
        low=batch(u[selected])
        for b,i in zip(low,selected):
            with scalar.mp.workdps(44):
                actual=scalar.kernel(scalar.event(u[i,:3,1:]))
                correction=float(j[i]*([1,4,1][ix])*(actual-b))
            rows.append(dict(seed=seed,index=int(i),index_order=ix,level=float(level[i]),
                     weighted_correction=correction))
    return rows

def audit():
    output={}
    with ProcessPoolExecutor(2) as pool:
        for z in [None]+[float(x) for x in (ROOT/'data/nine_z.txt').read_text().split()]:
            power,count,seed=(16,12,67109) if z is None else (13,8,81253)
            rows=sum(pool.map(_audit_one,[(z,i+seed,power) for i in range(count)]),[])
            correction=sum(r['weighted_correction'] for r in rows)/(2**power*count)
            size=sum(abs(r['weighted_correction']) for r in rows)/(2**power*count)
            print(z,len(rows),correction,size,flush=True)
            output[str(z)]=dict(selected=len(rows),mean_correction=correction,absolute_sum_normalized=size,rows=rows)
    (ROOT/'results/singlet_box_audit.json').write_text(json.dumps(output,indent=2)+'\n')

if __name__=='__main__':
    if 'stability' in sys.argv:
        stability()
    elif 'audit' in sys.argv:
        audit()
    else:
        run(int(sys.argv[1]),int(sys.argv[2]),'angles' in sys.argv,uniform='--uniform' in sys.argv)
