"""Emit the BDK box only, with the exact three-current projector.
All scalar box functions are independent of the residual azimuth."""
from pathlib import Path
import v20sing_compile as C
from types import SimpleNamespace
import sys,re,subprocess,ctypes as ct
from functools import lru_cache
import numpy as np

ROOT=C.ROOT;WORK=ROOT/'build/v20sing_mix'
def code():
    C.rows=([],[])
    C.record.cache_clear()
    a,b,s=C.arrays()
    B=C.private_module('singlet_box')
    def scalar(name):return C.Node('M.'+name,True)
    B.mp=SimpleNamespace(log=C.call('logl'))
    B.L0=C.call('L0');B.L1=C.call('L1')
    B.easy=lambda *args:scalar('E')
    B.triangle=lambda *args:scalar('I')
    B.hard=lambda x,t,*args:scalar('Br' if str(t)=='M.h' else 'Bu')
    k=object.__new__(B.K)
    k.a,k.b,k.s=a,b,s
    def ids(v,i,j):
        return set(map(int,re.findall('[1-6]',str(v.s[i,j]))))
    old=B.K.t
    def tshift(v,i,j,l):
        S=ids(v,i,j)|ids(v,i,l)
        if S=={1,2,3}or S=={4,5,6}:return scalar('h')
        if S=={1,2,4}or S=={3,5,6}:return scalar('j')
        return old(v,i,j,l)
    B.K.t=tshift
    lines=[]
    for m,hel in enumerate(('++','--','+-','-+')):
        T=B.tree(k,hel);F=B.F(k,hel)
        lines.append(f'   TT[ax][{m}]={T}; FF[ax][{m}]={F};')
    vals=C.rows[1]
    return '\n'.join(['  C TT[3][4],FF[3][4];',
       *vals,
       '  for(int ax=0;ax<3;++ax){',
       '   leptons(a,b,f,g,ax);',
       *C.rows[0],*lines,'  }'])
def compile(precision='long'):
    WORK.mkdir(parents=True,exist_ok=True)
    text=(ROOT/'src/v20sing_mixfast.cpp').read_text(encoding='utf-8')
    orig=(ROOT/'src/v20sing_eval.cpp').read_text(encoding='utf-8')
    aux=orig[orig.index('struct C{'):orig.index('struct Grid{')]+orig[orig.index('inline R sq'):orig.index('R triangle')]
    text=text.replace('// INTERFERENCE',code()).replace('// SUPPORT',aux)
    if precision=='double':
        text=re.sub(r'(\d)L\b',r'\1',text.replace('long double','double').replace('.L','.0'))
        text=re.sub(r'\b(log|sin|cos|acos|sqrt|fabs|log1p|atan|tan|atan2)l\(',r'\1(',text)
    f='calc_'+precision
    (WORK/(f+'.cpp')).write_text(text,encoding='utf-8')
    opts=['-O3','-march=native']if precision=='double'else ['-O2','-fno-tree-vectorize']
    subprocess.run(['g++',*opts,'-DSPEED_KERNEL','-fno-math-errno','-fno-trapping-math','-std=c++17',f+'.cpp','-shared','-static-libgcc','-static-libstdc++','-o',f+'.dll'],cwd=WORK,check=True)
    return WORK/(f+'.dll')
@lru_cache(None)
def lib(precision):
    f=WORK/('calc_'+precision+'.dll')
    if not f.exists():compile(precision)
    m=ct.CDLL(str(f))
    dp=np.ctypeslib.ndpointer(dtype='float64',flags='C_CONTIGUOUS')
    m.qg.argtypes=[ct.c_int,ct.c_double,dp,dp]
    m.qg.restype=None
    m.qgstable.argtypes=m.qg.argtypes
    m.qgstable.restype=None
    return m
def run(A,B,r,z,precision='long'):
    p=np.ascontiguousarray(np.column_stack(np.broadcast_arrays(A,B,r)),dtype=np.float64)
    q=np.empty((len(p),4))
    lib(precision).qg(len(p),float(z),p,q)
    return q
def stable(inp,z,precision='double'):
    p=np.ascontiguousarray(np.column_stack(np.broadcast_arrays(*inp)),dtype=np.float64)
    assert p.shape[1]==7
    q=np.empty((len(p),4))
    lib(precision).qgstable(len(p),float(z),p,q)
    return q
if __name__=='__main__':compile(sys.argv[1]if len(sys.argv)>1 else 'long')
