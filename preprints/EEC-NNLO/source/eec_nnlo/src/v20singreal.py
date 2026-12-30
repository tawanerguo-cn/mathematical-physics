"""Elementary unobserved-sphere integral of the matched vector-singlet RR.
Input columns P, L, w, Kx, Ky, Kz, optionally raw Cx, Cy, Cz.
Output columns same,cross,qg, three internal residuals and precision index.
The measure left over is dP d(L^2) dw dOmega_K/(4 pi).
"""
from v20singreal_gen import ROOT, WK, emit
from functools import lru_cache
import ctypes as ct
import subprocess, time, json
import numpy as np
DLL=WK/'core.dll'
def build():
    emit()
    subprocess.run(['g++','-O3','-ffp-contract=fast','-march=native','-mprefer-vector-width=128','-mstackrealign','-fno-tree-vectorize','-std=gnu++17','-fno-math-errno',
                    '-Ibuild/v20singreal','src/v20singreal.cpp','-S','-o',str(WK/'core.s')],
                   cwd=ROOT,check=True)
    asm=WK/'core.s'
    txt=asm.read_text(encoding='utf8')
    for a,b in (('movdqa','movdqu'),('movaps','movups'),('movapd','movupd')):
        txt=txt.replace(a,b)
    asm.write_text(txt,encoding='utf8')
    subprocess.run(['g++',str(asm),'-shared','-static','-lquadmath','-o',str(DLL)],cwd=ROOT,check=True)
@lru_cache(None)
def lib():
    deps=['src/v20singreal.cpp','src/v20singreal_gen.py','results/singlet_eik_wick.json']
    if not DLL.exists()or any((ROOT/n).stat().st_mtime>DLL.stat().st_mtime for n in deps):build()
    f=ct.CDLL(str(DLL));dp=np.ctypeslib.ndpointer(dtype='float64',flags='C_CONTIGUOUS')
    f.sphere_batch.argtypes=[ct.c_int,ct.c_double,dp,dp,ct.c_int,ct.c_double]
    f.sphere_batch.restype=None
    return f
def project(z,points,prec=0,tol=1.e-8,verify=True,raw=False):
    x=np.ascontiguousarray(points,dtype='float64')
    if x.ndim!=2 or x.shape[1]not in ((9,)if raw else (6,9))or not 0<float(z)<1 or prec not in (0,1,2):
        raise ValueError('bad shape')
    if not np.all((x[:,:3]>0)&(x[:,:3]<1)):raise ValueError('interior P,L,w required')
    if x.shape[1]==6:x=np.column_stack((x,np.zeros((len(x),3))))
    v=np.empty((len(x),7))
    lib().sphere_batch(len(x),z,x,v,prec+4*int(verify)+8*int(raw),tol)
    return v
def guard():
    from v20rfseven_guard import install
    import os
    install(800)
    if os.name=='nt':assert ct.windll.kernel32.SetPriorityClass(ct.c_void_p(-1),0x40)
