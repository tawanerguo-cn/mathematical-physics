"""Integrated pole and finite term in the hard-first bulk, excluding only four-fold differences."""
import ctypes as ct
from functools import lru_cache
from mpmath import mp
import numpy as np,time
from v20np5fa_kernels import save,load
from v20np5fa_spin import build
from v20np5fa_compact import collect,TABLE
from v20np5fa_hard import charts
from v20np5fa_joint import nodes,axes,cap
from v20np5fa_bulk import angular
@lru_cache(None)
def engine():
    h=build('compact',extra=('v20np5fa_n4.hpp',))
    V,I,D=ct.c_void_p,ct.c_int,ct.c_double
    h.ck13.argtypes=[D,V,I,V,I,I,I,V]
    h.ck13.restype=None
    h.ckedge.argtypes=h.ck13.argtypes
    h.ckedge.restype=None
    h.ckpair.argtypes=h.ck13.argtypes
    h.ckpair.restype=None
    return h
def order(z,n,m=None,k=None,edge=False,pair=False):
    m=m or n;k=k or n+6
    leg=np.ascontiguousarray([list(c['legs'])+list(TABLE[c['kind']])for c in collect()],np.int32)
    t,g=nodes(k)
    a=t**3;b=(1-t)**3
    w=g*3*(t*(1-t))**2/(a+b)**2
    grid=np.ascontiguousarray(np.concatenate([*nodes(n),*nodes(m),a/(a+b),b/(a+b),w]))
    y=np.empty(len(leg)if edge else (len(leg),2))
    fn=engine().ckedge if edge else engine().ckpair if pair else engine().ck13
    fn(z,leg.ctypes.data,len(leg),grid.ctypes.data,n,m,k,y.ctypes.data)
    assert np.isfinite(y).all()
    return y

def scale3(c,z,n):
    m,s,k,i,j,t,h,en,cut,ref=map(int,c[:10])
    x,w=nodes(n)
    a=x**4;b=(1-x)**4
    w=w*4*x**3*(1-x)**3/(a+b)**2
    ell=-np.log1p(-z)
    E={m:np.expm1(a/(a+b)*ell),s:np.expm1(b/(a+b)*ell),k:np.ones(n)}
    gl=6-i-j
    H=z/(1-z)
    A=E[0]*E[4];B=E[0]*E[gl];C=E[4]*E[gl]
    F=w*ell*A*ref*(2*A*H+B*B+C*C)/(2*z*z*(1-z)*H**3)
    log=2*np.log(E[gl])-3*np.log(H)
    return np.array([F.sum(),F@log])
def scale12_14(z,n=80):
    with mp.workdps(42):
        h=load('charted')
        pair=np.array([h['target'],h['rows'][-1]['sum'][1]])
        a=np.zeros(2);b=np.zeros(2)
        for c in charts():
            if int(c[10])&3!=3:continue
            u,v=scale3(c,z,n)
            for ax in axes(c):
                C,D=map(float,cap(*ax))
                a+=np.array([C*u,C*v+D*u])*4/int(c[11]*c[12])
            if c[5]==2:b+=np.array([pair[0]*u,pair[1]*u+pair[0]*v])/4
        return a,b
def known(z):
    return angular(z,30,4,32,3,1)if z<.8 else angular(z,30 if z==.99 else 28,4,30 if z==.99 else 28,3,-1)
def run(z,levels=(10,14,20,26)):
    pair=known(z)
    a,b=scale12_14(z)
    target=-pair[-2]-a[0]-b[0]
    print('target',z,target,'K12',a,'K14',b,flush=True)
    rows=[]
    for n in levels:
        t=time.monotonic()
        y=order(z,n)
        s=y.sum(0)
        err=s[0]-target
        pref=sum((pair[-2:],a,b,s))
        print(z,n,s,'residual',err,'sum',pref,'elapsed',round(time.monotonic()-t,2),flush=True)
        rows.append(dict(level=n,parts=y.tolist(),single=s.tolist(),residual=err,subtotal=pref.tolist()))
    save('global_'+str(z),dict(z=z,grid_masses=pair.tolist(),K12=a.tolist(),K14_adjacent=b.tolist(),
        target=target,levels=rows,warning='Raw single-soft quadrature ladder. K15 is omitted. The single-pole residual should vanish.'))
if __name__=='__main__':
    import sys
    for arg in sys.argv[1:]:
        a,*b=arg.split(',')
        run(float(a),tuple(map(int,b))or(10,14,20,26))
