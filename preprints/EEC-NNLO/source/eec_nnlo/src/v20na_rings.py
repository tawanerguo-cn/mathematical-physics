"""Real PS after exact integration of the complete (qbar,g) recoil sphere."""
from pathlib import Path
import numpy as np
import ctypes as ct,os
from functools import lru_cache
ROOT=Path(__file__).resolve().parents[1]
@lru_cache(None)
def kernel(quad=False):
    name='quad'if quad else 'ext'
    p=ROOT/'build/v20na_ps'/(name+('.dll'if os.name=='nt'else '.so'))
    if not p.exists():
        from v20na_psgen import build
        build(quad)
    f=ct.CDLL(str(p),winmode=0)if os.name=='nt'else ct.CDLL(str(p))
    a=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
    f.sphere.argtypes=[ct.c_int,a,a];f.sphere.restype=None
    f.rings.argtypes=[ct.c_int,ct.c_int,a,a,a,a];f.rings.restype=None
    return f
def sphere(*args,quad=False):
    x=np.ascontiguousarray(np.stack(np.broadcast_arrays(*args),axis=-1),float)
    out=np.zeros(x.shape[:-1])
    kernel(quad).sphere(out.size,x,out)
    return out
def fields(z,q,h,t,l):
    e=1-z
    w,v=q*h/e,(1-q)*h/z
    U=q*(1-q)/(e*z)
    g=U*h*h
    A=w+z*(1-w)*(1-v)
    B=(1-w)*(e+z*v)
    C=(1-v)*(z+e*w)
    D=(1-t)+t*B
    R=(1-t)+t*(1-g)
    S=(1-t)*R
    x=S/D
    b=(B*(1-t*t*g)+(1-t)**2*g)/D
    I,J,s=t*x*A,t*b,t*t*g
    Y=U*(z*(1+g)+(1-2*z)*A)
    Z=2*U*np.sqrt(z*e*B*C)
    weight=2*t*t*(1-g)*S*S/(q*(1-q)*D**3)
    return S,I,J,s,l,Y,Z,2*z*x*t,2*(1-z*x)*t,weight

def rings(z,q,h,t,l,order=16,quad=False,rule=None):
    vals=fields(z,q,h,t,l)
    X=np.ascontiguousarray(np.stack(np.broadcast_arrays(*vals),axis=-1),float)
    out=np.zeros(X.shape[:-1])
    if rule is not None:c,w=rule
    else:c=np.cos(np.pi*(np.arange(order)+.5)/order);w=np.ones(order)/order
    kernel(quad).rings(out.size,len(c),X,c,w,out)
    return out
def soft(z,q,h,t):
    from v20nasoft import ps
    a=ps(z,q,h,t)
    g=q*(1-q)/(z*(1-z))
    return a[0,0]+a[0,1]*np.log(g*h*h*t*t)
def scan(*args,quad=False):
    L=np.power(10.,-np.arange(1,11))
    expected=soft(*args)
    val=rings(*args,L,order=48,quad=quad)
    print(args,quad,expected,val,val-expected,flush=True)
if __name__=='__main__':
    for q in [False,True]:
        for p in [(.5,.4,.3,.5),(.5,.4,.06,.7),(.5,.4,.002,.7)]:
            scan(*p,quad=q)
