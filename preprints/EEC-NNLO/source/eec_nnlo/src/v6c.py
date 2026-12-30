"""Cut-free shifted Legendre moments for third antenna colour. See derivations/v6c.md."""
import ctypes as ct, sys,time,json, itertools
from pathlib import Path
from functools import lru_cache
import numpy as np
from scipy.stats import qmc
ROOT=Path(__file__).resolve().parents[1]
WORK=ROOT/'build/v6c'
ORDER=17

def testfn(z,x,zb=None):
    if zb is None:zb=1-z
    s=(np.log(z/zb)-np.log(x/(1-x)))**2
    return np.exp(-s/2)*((s-10)*s+15)/(8*np.sqrt(2*np.pi)*x*(1-x)*2*z*zb)

def vv(n,order=ORDER):
    from reference_vv_mom import mesh
    from reference_vv import LD,ThreeBody
    amp=ThreeBody(ROOT/'refs/reference/vv_real8.so')
    t=mesh(n,7,4)
    ans=np.zeros(abs(order),dtype=LD)
    loc=np.array([.01,.05,.1,.25,.5,.75,.9,.95,.99],dtype=LD)
    for a,wa in t:
        for b,wb in t:
            big=1/(1+a+a*b)
            inv=np.array([big,a*big,a*b*big])
            xi=np.array([inv[1]+inv[2],inv[0]+inv[2],inv[0]+inv[1]])
            z=inv*xi/np.prod(xi)
            k=np.polynomial.legendre.legvander(2*z-1,abs(order)-(11 if order<0 else 0)-1)
            if order<0:k=np.column_stack([k,testfn(z[:,None],loc,(np.prod(inv)*xi/(inv*np.prod(xi)))[:,None]),np.full(3,6*np.prod(inv)/np.prod(xi)>=1e-5),np.zeros(3)])
            j=(np.prod(inv)*xi/np.prod(xi))@k
            co=sum(amp(y,w)[:,2].sum() for y,w in itertools.permutations(inv,2))
            ans+=j*(a*big**3*wa*wb*co/4)
    return ans.astype(float)

@lru_cache(None)
def kernel(kind):
    lib=ct.CDLL(str(WORK/(kind+'.so')))
    fn=lib.scan6
    fn.argtypes=[ct.c_int]*3+[ct.c_void_p]*2
    return fn

def calc(n,x,kind='l',order=ORDER):
    x=np.asarray(x,dtype=float,order='C')
    assert x.shape[1]==3*(n%10)-6
    out=np.zeros((len(x),3+abs(order)))
    status=kernel(kind)(n,len(x),order,x.ctypes.data,out.ctypes.data)
    assert status==0,status
    return out

def block(n,seed,power,order=ORDER):
    return qmc.Sobol(3*(n%10)-6,scramble=True,seed=seed,bits=52).random_base2(power)

def sample(n,seed,power,order=ORDER):
    t=time.monotonic()
    x=block(n,seed,power,order)
    y=calc(n,x,order=order)
    # Replay high-cancellation corners without cutting any events.
    risk=(~np.isfinite(y).all(1))|(y[:,1]<(1e-7 if n%10==4 else 1e-11))|(abs(y[:,3])>(3000 if n%10==4 else 1e5))
    z=calc(n,x[risk],'q',order)
    # Precision audit in a disjoint band immediately outside the replay set.
    k=np.setdiff1d(np.argsort(y[:,1])[:risk.sum()+5],np.nonzero(risk)[0])[:5]
    d=calc(n,x[k],'q',order)-y[k]
    audit=abs(d[:,3:]).max()
    before=y[:,3].copy()
    y[risk]=z
    assert np.isfinite(y).all() and (y[:,:2]>0).all(),(n,seed)
    I=y[:,3:]
    legacy=(I[y[:,1]>=1e-6,-2:].sum(0)/len(x)).tolist() if order<0 else []
    return dict(legacy=legacy,n=n,seed=seed,power=power,order=order,volume=y[:,0].mean(),minedge=y[:,1].min(),
       replay=int(risk.sum()),bad=int((~np.isfinite(before)).sum()),audit=audit,
       raw=float(before.mean()) if np.isfinite(before).all() else None,
       mean=I.mean(0).tolist(),peak=(np.max(abs(I),axis=0)/len(x)).tolist(),
       cut=[y[y[:,1]>=c,3].sum()/len(x) for c in (1e-6,1e-8,1e-10,1e-12)],seconds=time.monotonic()-t)

def run(n,start,power,count,order=ORDER):
    vals=[]
    with (WORK/f'{n}_{start}_{power}.jsonl').open('w') as f:
        for seed in range(start,start+count):
            item=sample(n,seed,power,order)
            f.write(json.dumps(item,allow_nan=False)+'\n');f.flush()
            vals.append(item['mean'])
            print(seed,'%.2f'%item['seconds'],item['replay'],'%.3g'%item['audit'],'%.4g'%item['peak'][0],'%.4g'%item['minedge'],np.mean(vals,0)[:4].round(5),(np.std(vals,0)[:4]/max(len(vals)-1,1)**.5).round(5),flush=True)

def vv_floor(n,cut=1e-5):
    """Sharp floor in C = 6ab/[(1+a)(1+b)(1+ab)], logarithmic sorted Dalitz mesh."""
    from reference_vv import LD,ThreeBody
    amp=ThreeBody(ROOT/'refs/reference/vv_real8.so')
    v,w=np.polynomial.legendre.leggauss(n)
    def nodes(z):
        L=-np.log(LD(z))
        for x,q in zip((1+v.astype(LD))/2,w.astype(LD)/2):
            t=np.exp(-L*x)
            yield t,q*t*L
    ans=LD(0)
    m=LD(3)/cut-2
    for a,wa in nodes(2/(m+np.sqrt(m*m-4))):
        m=6*a/((1+a)*cut)-(1+a)
        for b,wb in nodes(2/(m+np.sqrt(m*m-4*a))):
            big=1/(1+a+a*b)
            inv=(big,a*big,a*b*big)
            W=2*a*b/((1+a)*(1+b)*(1+a*b))
            assert 3*W>cut
            co=sum(amp(y,w)[:,2].sum() for y,w in itertools.permutations(inv,2))
            ans+=W*(a*big**3*wa*wb*co/4)
    return float(ans)

if __name__=='__main__':
    if len(sys.argv)>1:run(*map(int,sys.argv[1:]))
    else:
        for n in (36,54,72,96):
            q=vv(n,-28)
            q[-2]=vv_floor(n)
            assert np.isfinite(q).all()
            print(n,q[[0,*range(17,27)]],flush=True)
            np.savetxt(WORK/f'vv6_{n}.txt',q)
