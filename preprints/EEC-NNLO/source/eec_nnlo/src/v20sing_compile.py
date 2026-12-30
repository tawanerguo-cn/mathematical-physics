# SPDX-License-Identifier: GPL-3.0-or-later
"""Compile the fixed MCFM and BDK expressions in the original Python modules.
No precomputed angular data or fits. Intermediate source under build/v20sing/."""
from pathlib import Path
import subprocess
from types import SimpleNamespace
from importlib.util import spec_from_file_location,module_from_spec
from functools import lru_cache
from itertools import product

ROOT=Path(__file__).resolve().parents[1]
WORK=ROOT/'build/v20sing'
def private_module(stem):
    spec=spec_from_file_location('_'+stem,ROOT/'src'/f'{stem}.py')
    obj=module_from_spec(spec)
    spec.loader.exec_module(obj)
    return obj

class Node:
    def __init__(self,x,sc=False):self.x=x;self.sc=sc
    def __str__(self):return self.x
    def __add__(self,y):return binary(self,y,'+')
    def __radd__(self,y):return binary(y,self,'+')
    def __sub__(self,y):return binary(self,y,'-')
    def __rsub__(self,y):return binary(y,self,'-')
    def __truediv__(self,y):return binary(self,y,'/')
    def __rtruediv__(self,y):return binary(y,self,'/')
    def __mul__(self,y):return binary(self,y,'*')
    def __rmul__(self,y):return binary(y,self,'*')
    def __neg__(self):return record(f'-{self}',self.sc)
    def __pow__(self,n):
        assert n>=1 and n==int(n)
        return self*self**(n-1) if n>1 else self
    def conj(self):return record(f'bar({self})',self.sc)

def wrap(v):return v if isinstance(v,Node) else Node(f'R({v})',True)
def binary(x,y,op):
    x,y=wrap(x),wrap(y)
    return record(f'{x}{op}{y}',x.sc and y.sc)

@lru_cache(None)
def record(expr,sc):
    row=rows[int(sc)]
    name=('u' if sc else 'v')+str(len(row))
    row.append(f'  const auto {name}={expr};')
    return Node(name,sc)
def call(name):
    def op(*args):
        assert all(q.sc for q in args)
        return record(name+'('+','.join(map(str,args))+')',True)
    return op
def arrays():
    return [{(i,j):Node(f'{nm}[{i}][{j}]',nm=='s') for i,j in product(range(1,7),repeat=2)} for nm in 'abs']

def make(kind):
    global rows
    rows=([],[])
    record.cache_clear()
    a,b,s=arrays()
    ans=0
    if kind=='box':
        B=private_module('singlet_box')
        B.mp=SimpleNamespace(log=call('logl'))
        for f in ['L0','L1','easy','hard','triangle']:setattr(B,f,call(f))
        k=object.__new__(B.K)
        k.a,k.b,k.s=a,b,s
        for hel in ('++','--','+-','-+'):
            ans+=B.tree(k,hel).conj()*B.F(k,hel)
    else:
        V=private_module('singlet_rv')
        V.np=SimpleNamespace(log=call('logl'),pi=Node('pi',True))
        V.spence=call('Li')
        V.tri=call('triangle')
        V.L0=lambda x,y:call('L0')(x/y)
        V.L1=lambda x,y:call('L1')(x/y)
        for hel in ('pp','pm'):
            _,F=V.primitive((a,b,s),hel)
            order=(0,3,4,1,2,6,5) if hel=='pp' else (0,3,4,1,2,5,6)
            def permute(u):return {(i,j):u[order[i],order[j]] for i,j in u}
            ps=(b,a,s) if hel=='pp' else (a,b,s)
            h,_=V.primitive(list(map(permute,ps)),hel,loop=False)
            ans+=F*h.conj()
    return '\n'.join(['R '+kind+'(const Grid& g,const int* p){',
         '  R s[7][7]; C a[7][7],b[7][7];',
         '  for(int i=1;i<=6;++i)for(int j=1;j<=6;++j)s[i][j]=g.s[p[i]][p[j]];',
         *rows[1],'  R result=0;',
         '  for(int h=0;h<6;++h){',
         '  for(int i=1;i<=6;++i)for(int j=1;j<=6;++j){a[i][j]=g.a[h][p[i]][p[j]];b[i][j]=g.b[h][p[i]][p[j]];}',
         *rows[0],f'  result+={ans}.x;','  }','  return result;','}'])

def compile(fast=True):
    WORK.mkdir(parents=True,exist_ok=True)
    header='// SPDX-License-Identifier: GPL-3.0-or-later\n// MCFM Wbb and BDK, emitted by v20sing_compile.py\n'
    header+=make('box')+'\n'+make('ff')+'\n'
    (WORK/'amps.hpp').write_text(header,encoding='utf-8')
    angles=(ROOT/'src/singlet_eik_angles.cpp').read_text(encoding='utf-8')
    body=(ROOT/'src/v20sing_eval.cpp').read_text(encoding='utf-8')
    def transform(s):
        if not fast:return s
        import re
        s=re.sub(r'(\d)L\b',r'\1',s.replace('long double','double').replace('.L','.0'))
        return re.sub(r'\b(log|sin|cos|acos|sqrt|fabs|log1p)l\(',r'\1(',s)
    (WORK/'angles.hpp').write_text(transform(angles),encoding='utf-8')
    (WORK/'eval.cpp').write_text(transform(body),encoding='utf-8')
    (WORK/'amps.hpp').write_text(transform(header),encoding='utf-8')
    dll='v20sing_fast.dll' if fast else 'v20sing.dll'
    subprocess.run(['g++','-O2','-std=c++17','-I../../src',*(['-DSPEED_KERNEL','-fno-math-errno','-fno-trapping-math','-march=native'] if fast else []),
                    'eval.cpp','-shared','-static-libgcc','-static-libstdc++','-o',dll],cwd=WORK,check=True)
    return WORK/dll
if __name__=='__main__':
    import sys
    compile('--long' not in sys.argv)

