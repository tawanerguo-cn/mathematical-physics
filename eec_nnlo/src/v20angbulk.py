import ctypes as ct
import numpy as np
from time import perf_counter
from functools import lru_cache
from v20angbuild import lib,build,root
import v19forest as raw
@lru_cache(None)
def kernel():
    if not lib.exists():build()
    return ct.CDLL(str(lib))
def event(s,z=-1,extended=True):
    edge=np.ascontiguousarray(s[np.triu_indices(5,1)],float)
    out=np.empty((6,3))
    kernel().checkjet(ct.c_void_p(edge.ctypes.data),ct.c_double(z),ct.c_void_p(out.ctypes.data),ct.c_int(extended))
    return out
def measurecheck():
    s=np.array(raw.point({},{}),dtype=float).astype(np.longdouble)
    s*=1.54
    h=s.sum()/2
    def y(b):return h**(-5*(1+b))*raw.eval5(s/h,b)[-1]
    d=np.longdouble('.00015')
    a=y(0);p=y(d);m=y(-d);ex=np.stack([a,(p-m)/(2*d),(p+m-2*a)/(2*d*d)],axis=1)
    r=event(s);u=event(s,extended=False)
    print('raw',r,'expected',ex)
    print('error',np.max(abs(ex-r),axis=0)/np.max(abs(ex),axis=0))
    for z,ext in [(-1,False),(-1,True),(.5,False)]:
        t=perf_counter()
        for j in range(24):v=event(s,z,ext)
        print(z,ext,(perf_counter()-t)/24)
def sample(x,chart,z='C',scale=6,extended=False):
    x=np.ascontiguousarray(x,dtype=float)
    assert x.ndim==2 and x.shape[1]==9 and np.all((x>0)&(x<1)) and scale>1
    out=np.zeros((len(x),19))
    kernel().sample(ct.c_int(len(x)),ct.c_int(chart),ct.c_void_p(x.ctypes.data),
         ct.c_double(-1 if z=='C' else float(z)),ct.c_double(scale),ct.c_int(extended),ct.c_void_p(out.ctypes.data))
    assert np.isfinite(out).all()
    return out[:,:18].reshape((-1,6,3)),out[:,18]
def grid(power,seed):
    from scipy.stats import qmc
    u=qmc.Sobol(9,bits=48,seed=seed).random_base2(power)
    return (np.floor(u*2**power)+.5)/2**power
def trial(z,power=7,seed=180,scale=6,extended=False):
    t=perf_counter()
    v=[];vol=[]
    for j in range(3):
        x,w=sample(grid(power,seed+787*j),j,z,scale,extended)
        v.append(x);vol.append(w)
    v=np.array(v)
    print(z,power,seed,'seconds',round(perf_counter()-t,2),'totals',v.sum(0).mean(0).round(3),
          'peak',np.max(abs(v),axis=(0,1,2))/2**power,'nonzero',np.mean(v[:,:,0,0]!=0,axis=1),flush=True)
    return v
