"""A measurement-preserving 4+5 sector for vector singlet. No bin smearing.
Polar angles in the time-like recoil P frame. Stripped kappa. Q^2=1.
"""
from pathlib import Path
import json,time
import numpy as np
from scipy.special import spence
from scipy.stats import qmc
import singlet_rv as rv
from singlet_rv_mc import four
import singlet_eik_tree as tree
from singlet_born import Gs
from itertools import combinations
ROOT=Path(__file__).resolve().parents[1]
sign=np.array([1.,-1.,-1.,-1.])
cross=[(0,2,1),(0,3,-1),(1,2,-1),(1,3,1)]
def dot(x,y):return (x*y*sign).sum(axis=-1)
def boost(v,K,M):
    # rest frame to K, active convention
    w=(K[:,1:]*v[:,1:]).sum(axis=1)
    E=(K[:,0]*v[:,0]+w)/M
    vec=v[:,1:]+K[:,1:]*((v[:,0]+w/(M+K[:,0]))/M)[:,None]
    return np.column_stack([E,vec])
def born(p):
    return Gs(*(2*dot(p[:,i],p[:,j]) for i,j in combinations(range(4),2)))
def radiate(p,v):
    # p[:,0:2] are measured. Their four-vectors are kept exactly.
    P=p[:,2]+p[:,3];M=np.sqrt(dot(P,P))
    x,a,b=v
    c=2*np.sqrt(a*(1-a))
    khat=np.column_stack([x*0+1,c*np.cos(2*np.pi*b),c*np.sin(2*np.pi*b),2*a-1])
    kh=khat*(M*x/2)[:,None]
    k=boost(kh,P,M)
    phat=boost(p[:,2],P*sign,M)
    lam=M*np.sqrt(1-x)
    kp=M[:,None]*np.array([1.,0.,0.,0.])-kh
    # This composition of boosts also tends to the identity as x goes to zero.
    l=boost(boost(phat*np.sqrt(1-x)[:,None],kp,lam),P,M)
    return np.stack([p[:,0],p[:,1],l,P-k-l,k],axis=1),M**2*x/2
def local(p,k):
    legs=[p[:,j] for j in range(4)]
    return -2*sum(s*dot(legs[i],legs[j])/(dot(legs[i],k)*dot(legs[j],k)) for i,j,s in cross)
def integrated(p,P):
    M2=dot(P,P)
    ell=out=0
    for i,j,s in cross:
        a,b=p[:,i],p[:,j]
        sij=2*dot(a,b)
        z=M2*sij/(4*dot(P,a)*dot(P,b))
        ell+=s*np.log(sij)
        out-=s*(np.log(z)**2+2*spence(z))
    return born(p)/32*(out-2*ell*np.log(M2))
def rr(v,z,real=lambda pp:np.array([tree.real(x) for x in pp])):
    p,j=four(v[:4],z)
    e,w=radiate(p,v[4:])
    def cut(order):
        t=p[:,order]
        u=e[:,order+[4]]
        return real(u)-born(t)*local(t,e[:,4])
    a=cut([0,1,2,3]);b=cut([0,2,1,3])
    g=real(e[:,[0,4,2,3,1]])
    return (j*w/32)[:,None]*np.column_stack([2*a,4*b,4*g])
def virtual(v,z):
    p,j=four(v[:4],z)
    P=p[:,2]+p[:,3]
    def term(t):
        return rv.sym(t)['RV4D']+integrated(t,P)
    return j[:,None]*np.column_stack([2*term(p),4*term(p[:,[0,2,1,3]])])
def run_block(params):
    seed,z,n,kind=params
    samples=qmc.Sobol(4 if kind=='v' else 7,scramble=True,seed=seed).random_base2(n)
    if kind=='v':fun=virtual
    else:
        real=compiled()
        fun=lambda x,z:rr(x,z,real)
    vals=np.concatenate([fun(s.T,z) for s in np.array_split(samples,max(1,2**(n-10)))])
    if not np.isfinite(vals).all():raise ArithmeticError('nonfinite sample')
    return np.array([vals[:2**k].mean(axis=0).tolist() for k in range(n-2,n+1)]+[np.max(abs(vals),axis=0).tolist()])
def run(kind,n,count,workers):
    from concurrent.futures import ProcessPoolExecutor
    start=time.time()
    first=13688 if kind=='v' else 56578
    data=dict(kind=kind,columns=['same','cross']+(['qg'] if kind!='v' else []),
       base2=n,shifts=count,first_seed=first,scope='stripped kappa, fixed measured pair, local recoil, no VV, no qqgg',rows=[])
    with ProcessPoolExecutor(workers) as pool:
        for point in (ROOT/'data/nine_z.txt').read_text().split():
            vals=np.stack(list(pool.map(run_block,[(first+i,float(point),n,kind) for i in range(count)])))
            stage=[]
            for k in range(3):
                blocks=vals[:,k,:]
                sums=blocks.sum(axis=-1)
                stage.append(dict(n=2**(n-2+k),mean=blocks.mean(axis=0).tolist(),se=(blocks.std(axis=0,ddof=1)/np.sqrt(count)).tolist(),
                    total=sums.mean(),total_se=sums.std(ddof=1)/np.sqrt(count)))
            data['rows'].append(dict(z=point,estimates=stage,full_blocks=vals[:,-2,:].tolist(),max_abs=vals[:,-1,:].max(axis=0).tolist()))
            (ROOT/'results'/('singlet_fixed_'+kind+'.json')).write_text(json.dumps(data,indent=2))
            print(point,stage[-1]['total'],stage[-1]['total_se'],round(time.time()-start,3),flush=True)
def compiled():
    import ctypes
    lib=ctypes.CDLL(str(ROOT/'build/reference_rr.so'))
    fp=lib.real_batch_ld
    ptr=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
    fp.argtypes=[ctypes.c_int,ptr,ptr]
    fp.restype=None
    def real(p):
        out=np.empty(len(p))
        fp(len(p),np.ascontiguousarray(p,dtype=np.float64),out)
        return out
    return real
if __name__=='__main__':
    import sys
    run(sys.argv[1],*map(int,sys.argv[2:]))
