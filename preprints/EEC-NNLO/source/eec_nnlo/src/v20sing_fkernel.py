# SPDX-License-Identifier: GPL-3.0-or-later
"""MCFM F only. The photon projection needs three helicity orientations.
The angular chart has already averaged the two assignments of the unmeasured pair."""
from pathlib import Path
import re,ctypes as ct,subprocess,sys
from functools import lru_cache
from types import SimpleNamespace
import numpy as np
import v20sing_compile as cg

ROOT=cg.ROOT;WORK=ROOT/'build/v20sing_f'
def amp():
    cg.rows=([],[])
    cg.record.cache_clear()
    a,b,s=cg.arrays()
    V=cg.private_module('singlet_rv')
    V.np=SimpleNamespace(log=cg.call('logl'),pi=cg.Node('pi',True))
    V.spence=cg.call('Li')
    V.tri=cg.call('triangle')
    V.L0=lambda x,y:cg.call('L0')(x/y)
    V.L1=lambda x,y:cg.call('L1')(x/y)
    pieces=[]
    for j,hel in enumerate(('pp','pm')):
        _,F=V.primitive((a,b,s),hel)
        order=(0,3,4,1,2,6,5)if hel=='pp'else(0,3,4,1,2,5,6)
        def permute(u):return {(i,j):u[order[i],order[j]]for i,j in u}
        ps=(b,a,s)if hel=='pp'else(a,b,s)
        h,_=V.primitive(list(map(permute,ps)),hel,loop=False)
        pieces.append(f'T[ax][{j}]={h};V[ax][{j}]={F};')
    # All scalar dependence is in s_ij for i,j<=4 and s56.
    assert not re.search(r's\[[1-4]\]\[[56]\]|s\[[56]\]\[[1-4]\]', ''.join(cg.rows[1]))
    return '\n'.join([*cg.rows[1],'  for(int ax=0;ax<3;ax++){',
       '   C a[7][7],b[7][7];',
       '   for(int i=1;i<=6;++i)for(int j=1;j<=6;++j){a[i][j]=g.a[ax][p[i]][p[j]];b[i][j]=g.b[ax][p[i]][p[j]];}',
       *cg.rows[0],*pieces,'  }'])

def compile(precision='double'):
    WORK.mkdir(exist_ok=True,parents=True)
    body=(ROOT/'src/v20sing_fkernel.cpp').read_text(encoding='utf-8')
    prior=(ROOT/'src/v20sing_eval.cpp').read_text(encoding='utf-8')
    support=prior[prior.index('struct C{'):prior.index('struct Grid{')]+prior[prior.index('inline R sq'):prior.index('R easy(')]
    body=body.replace('// SUPPORT',support).replace('// AMPLITUDE',amp())
    if precision=='double':
        body=re.sub(r'(\d)L\b',r'\1',body.replace('long double','double').replace('.L','.0'))
        body=re.sub(r'\b(log|sin|cos|acos|sqrt|fabs|log1p|atan|tan|atan2)l\(',r'\1(',body)
    file=WORK/('f_'+precision+'.cpp')
    file.write_text(body,encoding='utf-8')
    opts=['-O3','-march=native']if precision=='double'else['-O2','-fno-tree-vectorize']
    subprocess.run(['g++',*opts,'-std=c++17','-fno-trapping-math','-fno-math-errno','-DSPEED_KERNEL',file.name,'-shared','-static-libgcc','-static-libstdc++','-o',file.with_suffix('.dll').name],cwd=WORK,check=True)

@lru_cache(None)
def lib(precision):
    f=WORK/('f_'+precision+'.dll')
    if not f.exists():compile(precision)
    m=ct.CDLL(str(f))
    dp=np.ctypeslib.ndpointer(dtype='float64',flags='C_CONTIGUOUS')
    m.physical.argtypes=[ct.c_int,ct.c_double,dp,dp]
    m.physical.restype=None
    return m
def values(z,a,w,t,k,precision='double'):
    p=np.ascontiguousarray(np.column_stack(np.broadcast_arrays(a,w,t,k)),dtype=np.float64)
    v=np.empty((len(p),5),dtype=np.float64)
    lib(precision).physical(len(p),float(z),p,v)
    return v
if __name__=='__main__':compile(sys.argv[1]if len(sys.argv)>1 else 'double')
