"""Tensor Mellin cubature for PP and PG of the three-photon tree."""
from v20pure import *
import os,subprocess,time,ctypes as ct
from scipy.special import roots_legendre,eval_legendre
from itertools import product
from math import factorial
BUILD=ROOT/'build/v20pure'
@lru_cache(None)
def bind(fast=True):
    BUILD.mkdir(exist_ok=True,parents=True)
    from hashlib import sha256
    cpp=ROOT/'src/v20pure.cpp'
    stamp=sha256(cpp.read_bytes()+(ROOT/'src/v20purespin.hpp').read_bytes()).hexdigest()[:12]
    dll=BUILD/(('d'if fast else'e')+stamp+('.dll'if os.name=='nt'else'.so'))
    if not dll.exists():
        subprocess.run(['g++','-std=c++17','-O3','-march=native','-fno-math-errno','-fno-trapping-math','-shared',str(cpp),'-o',str(dll)]+
                   (['-DFAST']if fast else[])+([]if os.name=='nt'else['-fPIC']),check=True)
    f=ct.CDLL(str(dll),winmode=0) if os.name=='nt'else ct.CDLL(str(dll))
    v=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
    w=np.ctypeslib.ndpointer(dtype=np.int32,flags='C_CONTIGUOUS')
    f.tensor.argtypes=[ct.c_double,ct.c_int,w,v,ct.c_int,v,ct.c_int,v,v]
    f.point.argtypes=[ct.c_double,ct.c_int,ct.c_int,v,v]
    f.point.restype=f.tensor.restype=None
    return f
def point(z,i,X,fast=False):
    X=np.ascontiguousarray(X,float).reshape(-1,7)
    out=np.empty((len(X),5))
    bind(fast).point(z,i,len(X),X,out)
    return out
@lru_cache(None)
def gauss(n):
    x,w=roots_legendre(n)
    return (1+x)/2,w/2
@lru_cache(None)
def rad(n,g,scale=1.,power=1.,tiny=1.e-16):
    # Analytic moments from x^a P_j(2x-1). Integrate (f-f0)/x exactly
    # on the n interpolating nodes plus the residue f0 at x=0.
    x,w=gauss(n)
    with mp.workdps(32):
        M=[]
        for j in range(n):
            vals=[(-mp.mpf(g*power))**h for h in range(4)]
            for l in range(j):
                a=mp.mpf(g*power);P=[mp.zero]*4
                for h in range(4):
                    P[h]=((-l*vals[h])+(a*(vals[h-1]-P[h-1])if h else 0))/(l+2)
                vals=P
            M.append(list(map(float,vals)))
    V=eval_legendre(np.arange(n)[:,None],2*x-1)
    W=(np.array(M).T@(V*(2*np.arange(n)+1)[:,None]))*w/x
    q=np.r_[0.,x]
    den=scale+(1-scale)*q
    N=np.zeros((5,n+1))
    N[0,0]=1/(g*power);N[1:,1:]=W;N[1:,0]=-W.sum(axis=1)
    if scale==-1:
        if power!=2:raise ValueError('sine map needs a double zero')
        y=np.pi*q/2
        r=np.sin(y)**2
        J=np.r_[2.,2*y[1:]/np.tan(y[1:])]
        L=2*g*np.log(np.pi/2*np.sinc(q/2))
    elif scale==0:
        h=1+power*(1-q)
        L=g*np.log(h)
        J=power*(power+1)*(1-q)/h
        r=q**power*h
    else:
        L=-power*g*np.log(den)
        J=power*scale/den
        r=(q/den)**power
    D=np.array([J*sum(N[h]*L**(k-h)/factorial(k-h)for h in range(k+1))for k in range(5)])
    r[0]=tiny
    return np.ascontiguousarray(np.column_stack([r,D.T]))
@lru_cache(None)
def splitp(n,pg,order=1):
    # Map 1-p to x^order. Extract its exact power in the gluon regulator.
    x,w=gauss(n)
    if order==-1:
        base=splitp(n,pg,2).copy()
        base[:,0]=np.cos(x*np.pi/2)**2
        base[:,2:]*=(np.pi**2/4*np.sinc(x))[:,None]
        return base
    if order==0:
        base=splitp(n,pg,2).copy()
        base[:,0]=(1-x)**2*(1+2*x)
        base[:,2:]*=(3*(1-x))[:,None]
        return base
    with mp.workdps(32):
        M=[]
        for j in range(n):
            vals=[mp.mpf(int(k==0)if not pg else (-2)**k)/order for k in range(5)]
            for l in range(j):
                a=mp.mpf(2*order*int(pg));P=[mp.zero]*5
                for h in range(5):
                    P[h]=(((order-1-l)*vals[h])+(a*(vals[h-1]-P[h-1])if h else 0))/(order+1+l)
                vals=P
            M.append(list(map(float,vals)))
    V=eval_legendre(np.arange(n)[:,None],2*x-1)
    W=(np.array(M).T@(V*(2*np.arange(n)+1)[:,None]))*w*order
    return np.ascontiguousarray(np.column_stack([1-x**order,2*order*pg*np.log(x),W.T]))
def ang(n,rot=0.5):
    h=np.pi*(np.arange(n)+.5)/n
    k=np.pi*(np.arange(2*n)+rot)/n
    H,K=np.meshgrid(h,k)
    return np.ascontiguousarray(np.column_stack([np.cos(H.ravel()),np.sin(H.ravel()),np.cos(K.ravel()),np.sin(K.ravel()),np.full(H.size,1/H.size)]))
def block(z,i,radial,angles,pgrid,fast=True):
    n=np.array(list(map(len,radial)),np.int32)
    assert len(n)==4
    out=np.zeros(5)
    bind(fast).tensor(z,i,n,np.concatenate(radial),len(pgrid),pgrid,len(angles),angles,out)
    if not np.isfinite(out).all():raise ArithmeticError((i,n,z))
    return out
def ordinary(n,power=1.):
    x,w=gauss(n)
    rule=np.zeros((n,6))
    rule[:,0]=x**power
    rule[:,2]=w*power*x**(power-1)
    return rule
def evaluate(z=.5,n=5,m=None,h=None,scale=1.,power=2.,tiny=1.e-22,fast=True,rows=range(12),rot=.5,roots=True,edge=2,smooth=False):
    t=time.perf_counter()
    h=h or n
    rr=[rad(n,g,scale,power,tiny) for g in (2,1,2,1)]
    angles=ang(m or n,rot)
    out={}
    for i in rows:
        pgrid=splitp(h,i>=6,0 if smooth else 1)
        if roots and 6<=i<10:
            u=ordinary(n,edge)
            u[:,0]=1-u[:,0]
            a=block(z,i+6,[*rr[:2],u,rr[-1]],angles,splitp(h,True,0 if smooth else edge),fast=fast)
        else:a=block(z,i,rr,angles,pgrid,fast=fast)
        out[i]=a.tolist()
    v={k:sum((np.asarray(out[i])for i in rows if (i<6)==(k=='PP')),start=np.zeros(5)).tolist()for k in ['PP','PG']}
    return dict(z=z,n=n,m=m or n,h=h,scale=scale,power=power,tiny=tiny,fast=fast,
                roots=roots,rot=rot,edge=edge,smooth=smooth,rows=out,seconds=time.perf_counter()-t,**v)
if __name__=='__main__':
    import sys
    for j in sys.argv[1:]:
        sm=j.startswith('s')
        a=evaluate(.5,*map(int,j.lstrip('s').split(',')),scale=0 if sm else 1,smooth=sm)
        print(j,a['seconds'],a['PP'],a['PG'],flush=True)
        (ROOT/f'results/v20pure_tensor_{j.replace(",","_")}.json').write_text(json.dumps(a,allow_nan=False,indent=1)+'\n',encoding='utf8')
