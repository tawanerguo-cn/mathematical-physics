"""Three flavour-independent single-pair faces after aligning retained energies."""
import os,json,subprocess
from pathlib import Path
import ctypes as ct
from functools import lru_cache
import numpy as np
from scipy.stats import qmc
root=Path(__file__).resolve().parents[1]
folder=root/'build'/'v20np5'

def read(tag):return json.loads((root/f'results/{tag}.json').read_text(encoding='utf8'))
def lib(k):return folder/('v20np5'+str(k)+('.dll' if os.name=='nt' else '.so'))
def header():
    s=(root/'src/v4b_poly.hpp').read_text(encoding='utf-8-sig')
    s=s.replace('void gg(','void np5_gg(').replace('T Z,T *F','T Z,T r,T *F')
    old='const T I=Y*Y/(4*b*c*d*e),J=I/f,S=(Z/f*Y)*(Z/f*Y);'
    assert old in s
    return s.replace(old,"""const T U0=Y*Y/(4*(b?b:r)*(c?c:r)*(d?d:r)*(e?e:r));
const T I=f?U0:0,J=U0/(f?f:r),S=r&&f?0:(Z/(f?f:r)*Y)*(Z/(f?f:r)*Y);""")

def ref_header():
    import v20angpairaxis as original
    old=original.folder;original.folder=folder
    try:
        s=(folder/original.project(False)).read_text(encoding='utf8')
    finally:original.folder=old
    s=s.replace('namespace v20ap {','namespace v20ap {\nstatic int subrow;')
    s=s.replace('T G=emit(L,i0,j0,p,P);','T G=subrow?0:emit(L,i0,j0,p,P);')
    s=s.replace('for(int m=0;m<2;m++){','for(int m=0;m<2;m++)if(subrow==m+1){')
    assert s.count('subrow')==3
    return s

def build(k):
    folder.mkdir(exist_ok=True,parents=True)
    ref=k==2
    file='v20np5_reference.hpp' if ref else 'v20np5_gg.hpp'
    (folder/file).write_text(ref_header() if ref else header(),encoding='utf8')
    src='src/v20np5_ref.cpp' if ref else 'src/v20np5.cpp'
    subprocess.run(['g++','-O3','-std=c++17','-fno-math-errno','-shared',
                    '-static' if os.name=='nt' else '-fPIC',
                    '-DWIDE' if k else '-march=native','-Ibuild/v20np5','-Isrc',src,
                    '-o',str(lib(k))],cwd=root,check=True)

@lru_cache(None)
def kernel(k):
    if not lib(k).exists():build(k)
    h=ct.CDLL(str(lib(k)))
    if k==2:h.np5_ref.restype=None
    else:h.np5_unit.restype=h.np5_check.restype=None
    return h
def check(e,t,c,x,m,k=1):
    e=np.ascontiguousarray(e,dtype=float)
    if e.shape!=(4,) or not 0<x<=.5 or not -1<=m<4:raise ValueError((e,x,m))
    out=np.empty((3,3,2))
    f=kernel(k).np5_ref if k==2 else kernel(k).np5_check
    f(ct.c_void_p(e.ctypes.data),ct.c_double(t),ct.c_double(c),ct.c_double(x),
      ct.c_int(m),ct.c_void_p(out.ctypes.data))
    return out

POWERS=(1.6,3.2,2.3,1.7,1.2)
def unit(z,nodes,orient=1,wide=False,powers=POWERS):
    nodes=np.asarray(nodes,float)
    if not 0<float(z)<1 or not np.all((nodes>0)&(nodes<1)):raise ValueError('open cube')
    a,b,f,d,g=powers
    x,r,u,q,v=nodes.T
    jac=a*x**(a-1)*b/r*d*q**(d-1)
    def warp(x,p):
        den=x**p+(1-x)**p
        h=x**p/den;s=(1-x)**p/den
        return h,s,p*h*s/(x*(1-x))
    u,ub,du=warp(u,f);v,_,dv=warp(v,g)
    args=np.ascontiguousarray(np.stack([.5*x**a,r**b,u,ub,q**d,v],axis=1))
    out=np.empty((len(x),3,3,4))
    kernel(int(wide)).np5_unit(ct.c_int(len(x)),ct.c_double(float(z)),ct.c_void_p(args.ctypes.data),
                               ct.c_int(orient),ct.c_void_p(out.ctypes.data))
    if not np.all(np.isfinite(out)):raise ArithmeticError('nonfinite kernel')
    return out*(jac*du*dv)[:,None,None,None]

def reference(z=.5):
    points=read('v20angtri_assemble')['points']
    key=next(k for k in points if k!='C' and float(k)==float(z))
    pole=np.array(points[key]['pair_pole_by_difference'][:3])
    J=np.array(read('v19extend')['points'][key]['values'],float)[:3,:2]
    shift=np.array(read('v20angpairgpl_check')[key]['sum'][:3])
    return np.c_[pole,2*J],shift

def half_faa(tag='test'):
    """Exploratory Qpair and H5-B at z=1/2. B has no trusted integral here."""
    d=read('v20np5_'+tag)['full']
    return dict(pole=d['rows']['mean'][2][0],pole_ref=d['ref'][2][0],
                raw=d['rows']['mean'][2][1],pair=d['controlled']['mean'][2],
                stderr=d['controlled']['se'][2],H5_minus_B=d['H5_minus_B']['mean'][2])
if __name__=='__main__':
    for k in (0,1,2):build(k)
