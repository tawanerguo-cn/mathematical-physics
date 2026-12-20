# SPDX-License-Identifier: GPL-3.0-or-later
"""Spinor check independent of the elliptic Bqq and the GP azimuthal reduction.
Use the same measured-recoil coordinates as the F angular sectors. All generated
files are local to build/v20ninesing.
"""
from v20ninesing import ROOT,DATA,guard,record,path,read
if __name__=='__main__':guard()
from pathlib import Path
import ctypes as ct
import sys,subprocess,time,re
from functools import lru_cache
from types import SimpleNamespace
import numpy as np
from scipy.special import hyp2f1
from v20sing_fseries import nodes,angular
import v20sing_compile as cg

def emit():
    cg.rows=([],[]);cg.record.cache_clear()
    a,b,s=cg.arrays()
    B=cg.private_module('singlet_box')
    B.mp=SimpleNamespace(log=cg.call('logl'))
    for f in ['L0','L1','easy','hard','triangle']:setattr(B,f,cg.call(f))
    k=object.__new__(B.K);k.a,k.b,k.s=a,b,s
    # In a relabelled amplitude, replace a triple containing both
    # leptons by its physical complement before extracting scalars.
    old=B.K.t
    def triple(t,i,j,l):
        ids=set(map(int,re.findall('[1-6]',str(t.s[i,j])+str(t.s[i,l]))))
        if {5,6}<=ids:
            u,v,w=sorted(set(range(1,7))-ids)
            return s[u,v]+s[u,w]+s[v,w]
        return old(t,i,j,l)
    B.K.t=triple
    link=[]
    for i,hel in enumerate(('++','--','+-','-+')):
        T=B.tree(k,hel);V=B.F(k,hel)
        link.append(f'    T[ax][{i}]={T};V[ax][{i}]={V};')
    assert not re.search(r's\[[1-4]\]\[[56]\]|s\[[56]\]\[[1-4]\]',''.join(cg.rows[1]))
    return '\n'.join([*cg.rows[1],
        '  for(int ax=0;ax<3;++ax){',
        '    C a[7][7],b[7][7];',
        '    for(int i=1;i<=6;++i)for(int j=1;j<=6;++j){a[i][j]=g.a[ax][p[i]][p[j]];b[i][j]=g.b[ax][p[i]][p[j]];}',
        *cg.rows[0],*link,'  }'])
def build():
    DATA.mkdir(parents=True,exist_ok=True)
    def source(name):return (ROOT/'src'/name).read_text(encoding='utf-8')
    old=source('v20sing_eval.cpp')
    ang=source('singlet_eik_angles.cpp')
    base=source('v20sing_fkernel.cpp')
    support=(old[old.index('struct C{'):old.index('struct Grid{')]+old[old.index('inline R sq'):old.index('#include "amps.hpp"')])
    code=base[:base.index('void compute(')].replace('// SUPPORT',support).replace('// AMPLITUDE',emit())
    code=code.replace('T[3][2],V[3][2]','T[3][4],V[3][4]').replace('for(int i=0;i<2;++i)','for(int i=0;i<4;++i)')
    code+=ang[ang.index('R primitive('):ang.index('extern "C" void eik_real')]
    code+=old[old.index('R Gsoft('):old.index('R fullloop(')]
    code+=base[base.index('void compute('):base.index('  const int O[][7]')]
    code+='''
  const int i[]={0,1,2,3,4,5,6},m[]={0,1,3,2,4,5,6},h[]={0,3,4,1,2,5,6};
  ans[0]=ordered(g,i)/16;
  ans[1]=ordered(g,h)/16;
  ans[2]=Gsoft(g,i)*2;
  ans[3]=Gsoft(g,m)*4;
}
extern "C" void batch(int n,double z,const double*p,double*out){
  for(int i=0;i<n;++i,p+=4,out+=4)compute(z,p[0],p[1],p[2],p[3],out);
}
'''
    (DATA/'v20ninesing_spin.cpp').write_text(code,encoding='utf-8')
    subprocess.run(['g++','-O2','-fno-tree-vectorize','-fno-math-errno','-DSPEED_KERNEL','-std=c++17','-shared','-static-libgcc','-static-libstdc++','v20ninesing_spin.cpp','-o','v20ninesing_spin.dll'],cwd=DATA,check=True)

@lru_cache(None)
def kernel():
    target=DATA/'v20ninesing_spin.dll'
    if not target.exists():build()
    f=ct.CDLL(str(target))
    dp=np.ctypeslib.ndpointer(dtype='float64',flags='C_CONTIGUOUS')
    f.batch.argtypes=[ct.c_int,ct.c_double,dp,dp]
    f.batch.restype=None
    return f

def calc(z,n,kind='legendre',shape=(1,1,4,1)):
    st=time.perf_counter()
    f=kernel();z=float(z)
    if isinstance(n,int):n=(n,n,n,n)
    rows=[];peak=[0.]*4
    for a,w,u,v,W in nodes(n,kind,shape):
        d=np.sqrt(1-z+z*a*a)
        factor=(1-w+d*w)*(d*(1-w)+w)
        base=W*a*((1-a)*(1+a))**5*(w*(1-w))**2/factor**3*(8/np.pi)
        tab=[]
        for t,k,j in angular(a,z,u,v):
            wt=base*(1-k*k)*j/((1+t*t)*(1+k*k)**2)
            args=np.ascontiguousarray(np.column_stack((a,w,t,k)))
            q=np.empty((len(a),4))
            f.batch(len(a),z,args,q)
            if not np.isfinite(q).all():raise ArithmeticError('nonfinite spin recoil chart')
            weighted=wt[:,None]*q
            peak=np.maximum(peak,np.max(np.abs(weighted),axis=0))
            tab.append([*np.sum(weighted,axis=0),np.sum(wt)])
        rows.append(tab)
    cut=np.sum(rows,axis=0)
    q=cut.sum(0)
    row=dict(z=z,n=n,kind=kind,shape=list(shape),Bqq=q[0],Bgg=q[1],GP_same=q[2],GP_cross=q[3],GP=q[2]+q[3],
             phase=q[-1],phase_error=q[-1]-hyp2f1(3,3,7,z)/360,peak=peak.tolist(),sectors=cut.tolist(),seconds=time.perf_counter()-st)
    from v20ninesing_fold import folded
    return folded(row)
def run(z,j):
    target=path(z,'spin',j)
    if target.exists():
        from v20ninesing_fold import folded
        return folded(read(target))
    n=((8,8,6,6),(12,12,10,8),(16,16,12,10),(22,22,16,14))[j]
    r=calc(z,n)
    record(target,r)
    print(z,j,r['Bqq'],r['Bgg'],r['GP'],r['phase_error'],r['seconds'],flush=True)
    return r
if __name__=='__main__':
    for z in sys.argv[2:]:
        for j in map(int,sys.argv[1]):run(z,j)
