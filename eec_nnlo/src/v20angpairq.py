"""Direct first-dimensional-derivative pair face, applied before angle measurement."""
from v20angpair import root,folder
import json,os,ctypes as ct,subprocess
import numpy as np
from functools import lru_cache
from scipy.stats import qmc
from scipy.special import betaln,xlogy
from v20angcv import w
def lib(speed):
    return folder/('pairq'+str(int(speed))+('.dll'if os.name=='nt'else '.so'))
def build(speed=False):
    folder.mkdir(exist_ok=True,parents=True)
    src=(root/'src/v20angpairq.cpp').read_text(encoding='utf8')
    from v20angpairaxis import project
    src=src.replace('v20angpair.hpp',project(speed))
    (folder/'v20angpairq.cpp').write_text(src,encoding='utf8')
    subprocess.run(['g++','-std=c++17','-O3',('-march=native' if speed else '-fno-tree-vectorize'),'-fno-math-errno','-shared',('-static' if os.name=='nt' else '-fPIC'),'-Isrc','build/v20ang/v20angpairq.cpp','-o',str(lib(speed))],cwd=root,check=True)
@lru_cache(None)
def kernel(speed=False):
    if not lib(speed).exists():build(speed)
    return ct.CDLL(str(lib(speed)))
def raw(p,energies,t,c,z='C',power=0,speed=False):
    a=np.ascontiguousarray(np.stack([*energies,t,c],axis=1),float)
    out=np.empty((len(a),5,2))
    Z=-1. if z=='C' else float(z)
    kernel(speed).fast(ct.c_int(len(a)),ct.c_int(p),ct.c_void_p(a.ctypes.data),ct.c_double(Z),ct.c_double(power),ct.c_void_p(out.ctypes.data))
    if Z>0:out*=np.exp(power*(xlogy(Z,Z)+xlogy(1-Z,1-Z))-betaln(1+power*Z,1+power*(1-Z)))
    assert np.isfinite(out).all()
    return out
def inputs(n,seed):
    # stratify permutations separately
    return qmc.Sobol(6,seed=seed,scramble=True).random_base2(n)
def sweep(p,node,order,powers=(1.8,1.65,1.6,1.6,1.75),speed=False,endpoint=None,z='C',power=0):
    q=node.T.copy()
    g=np.array(powers)[:,None]
    x,y,u,v,h=q[:5]**g
    jac=np.prod(g[:4]/q[:4],axis=0)
    cs=q[5]
    a=1.35
    direct=cs**a/(cs**a+(1-cs)**a)
    c=np.clip(np.cos(np.pi*direct),np.nextafter(-1.,0.),np.nextafter(1.,0.))
    angular_log=2*np.log(np.sin(np.pi*direct))-np.log((1-c)*(1+c))
    jac=jac*a*direct*(1-direct)/(cs*(1-cs))
    e=np.empty((5,len(q.T)))
    i=order%3;j=(i+1+order//3)%3
    e[i]=1;e[j]=x;e[3-i-j]=x*y
    def get(T):
        h=1+T-2*np.sqrt(T)*c
        cap=np.sqrt(2)*e[0] if not np.any(T) else np.sqrt(2)*np.minimum.reduce([e[0]/np.sqrt(h),e[1]/np.sqrt(T),e[2]/np.sqrt(T*h)])
        e[3]=cap*u
        e[4]=(np.sqrt(2)*e[p] if p!=3 else cap)*v
        f=raw(p,e,T,c,z,power,speed)
        f[:,:,1]+=angular_log[:,None]*f[:,:,0]
        return f
    m=1 if p==1 else 2
    w0=2 if p==1 else 1
    T0=np.minimum(1,np.minimum(e[1],e[2])/e[0])**2
    L=np.log(T0)
    if endpoint is None:endpoint=0
    F=get(np.minimum(endpoint,T0*1.e-6))
    t=T0*h
    A=get(t)-F;A[:,:,1]+=m*A[:,:,0]*np.log(t)[:,None]
    A*= (g[4]/q[4])[:,None,None]
    t=np.exp((1-q[4])*L+q[4]*np.log(2))
    B=get(t);B[:,:,1]+=m*B[:,:,0]*np.log(t)[:,None]
    B*= (np.log(2)-L)[:,None,None]
    C=F*L[:,None,None]
    C[:,:,1]+=m*F[:,:,0]*(L**2/2)[:,None]
    return np.concatenate([A,B,C,F],axis=2)*(w0*jac[:,None,None])
