"""FAf pair, with daughter and detector energies integrated in common coordinates."""
from pathlib import Path
from functools import lru_cache
import subprocess, os, json, ctypes as ct
import numpy as np
from scipy.stats import qmc

root=Path(__file__).resolve().parents[1]
folder=root/'build'/'napair'
def read(name):
    return json.loads((root/'results'/f'{name}.json').read_text(encoding='utf8'))

def gg():
    s=(root/'src/v4b_poly.hpp').read_text(encoding='utf-8-sig')
    s=s.replace('void gg(','void napair_gg(').replace('T Z,T *F','T Z,T r')
    a='const T I=Y*Y/(4*b*c*d*e),J=I/f,S=(Z/f*Y)*(Z/f*Y);'
    assert s.count(a)==1
    s=s.replace(a,"""const T J=Y*Y/(4*(b?b:r)*(c?c:r)*(d?d:r)*(e?e:r)*(f?f:r));
const T S=r&&f?0:(Z/(f?f:r)*Y)*(Z/(f?f:r)*Y);""")
    # Only the gluon pair A[0:2] survives in this colour.
    s=s.replace('A[2]+=S;','')
    return '\n'.join(a for a in s.splitlines() if not a.startswith(('F[','A[2]','A[3]')))+'\n'

def dll(wide):
    return folder/('v20napair'+str(int(wide))+('.dll' if os.name=='nt' else '.so'))
def build(wide=False):
    folder.mkdir(parents=True,exist_ok=True)
    (folder/'v20napair_gg.hpp').write_text(gg(),encoding='utf8')
    subprocess.run(['g++','-O3','-std=c++17','-fno-math-errno','-shared',
                    '-static' if os.name=='nt' else '-fPIC',
                    '-DWIDE' if wide else '-march=native','-Ibuild/napair',
                    'src/v20napair.cpp','-o',str(dll(wide))],cwd=root,check=True)
@lru_cache(None)
def kernel(wide):
    if not dll(wide).exists():build(wide)
    k=ct.CDLL(str(dll(wide)))
    k.napair.restype=k.napair_check.restype=k.napair_gluon.restype=None
    return k

def check(e,t,c,x,wide=False,orient=-1):
    e=np.ascontiguousarray(e,float)
    assert e.shape==(4,)
    a=np.empty((3,2))
    kernel(wide).napair_check(ct.c_void_p(e.ctypes.data),ct.c_double(t),ct.c_double(c),
                              ct.c_double(x),ct.c_int(orient),ct.c_void_p(a.ctypes.data))
    return a

POWERS=(1.5,3.2,2.3,1.7,1.2)
def unit(z,nodes,orient=1,wide=False,powers=POWERS):
    if not 0<float(z)<1:raise ValueError(z)
    a,b,f,d,g=powers
    x,r,u,q,v=np.asarray(nodes,dtype=float).T
    if not np.all((np.asarray(nodes)>0)&(np.asarray(nodes)<1)):raise ValueError('open cube')
    jac=a*x**(a-1)*b/r*d*q**(d-1)
    def warp(x,p):
        den=x**p+(1-x)**p
        h=x**p/den;s=(1-x)**p/den
        return h,s,p*h*s/(x*(1-x))
    u,ub,du=warp(u,f);v,_,dv=warp(v,g)
    args=np.ascontiguousarray(np.stack([.5*x**a,r**b,u,ub,q**d,v],axis=1))
    out=np.empty((len(x),3,4))
    kernel(wide).napair(ct.c_int(len(x)),ct.c_double(float(z)),ct.c_void_p(args.ctypes.data),
                         ct.c_int(orient),ct.c_void_p(out.ctypes.data))
    if not np.isfinite(out).all():raise ArithmeticError('nonfinite kernel')
    return out*(jac*du*dv)[:,None,None]

def sample(z,n,seed,**kw):
    x=qmc.Sobol(5,scramble=True,seed=seed).random_base2(n)
    return unit(z,x,**kw)
def reference(z):
    table=read('v20angtri_assemble')['points']
    key=next((k for k in table if k!='C' and float(k)==float(z)),None)
    if key is None:
        from v20angpairgpl_eval import pair_pole
        return [float(pair_pole(str(z))[4]),None,None]
    pair=table[key]['pair_pole_by_difference'][4]
    J=read('v19extend')['points'][key]['values'][4]
    return [pair]+[2*float(t) for t in J[:2]]

def estimate(z):
    """Return the archived FAf dz coefficients. `stderr` is scramble error only."""
    for key,row in read('v20napair')['points'].items():
        if float(z)==float(key):return row
    raise ValueError('No archive at z. Use v20napair_run.integrate(z,n,seeds).')
