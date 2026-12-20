# SPDX-License-Identifier: GPL-3.0-or-later
"""Four-body C moment. Direct event, six weighted pairs and both soft maps."""
from v20cms import *
import re,subprocess
WORK=ROOT/'build/v20cms'
def build(prec):
    from v20ninesing_spin import emit
    from v20sing_fkernel import amp
    def code(name):return (ROOT/'src'/name).read_text(encoding='utf8')
    old=code('v20sing_eval.cpp');base=code('v20sing_fkernel.cpp');ang=code('singlet_eik_angles.cpp')
    support=old[old.index('struct C{'):old.index('struct Grid{')]+old[old.index('inline R sq'):old.index('#include "amps.hpp"')]
    text=base[:base.index('void compute')].replace('// SUPPORT',support).replace('// AMPLITUDE',amp())
    box=base[base.index('R ordered'):base.index('void fill')].replace('// AMPLITUDE',emit())
    text+=box.replace('T[3][2],V[3][2]','T[3][4],V[3][4]').replace('for(int i=0;i<2;++i)','for(int i=0;i<4;++i)').replace('R ordered','R box')
    text+=ang[ang.index('R primitive('):ang.index('extern "C" void eik_real')]
    text+=code('v20cms_four.cpp')
    if prec=='double':
        text=re.sub(r'(\d)L\b',r'\1',text.replace('long double','double').replace('.L','.0'))
        text=re.sub(r'\b(log|sin|cos|acos|sqrt|fabs|log1p|atan|tan|atan2)l\(',r'\1(',text)
    WORK.mkdir(exist_ok=True,parents=True)
    cpp=WORK/('four_'+prec+'.cpp')
    cpp.write_text(text,encoding='utf8')
    subprocess.run(['g++','-O3','-march=native','-mprefer-vector-width=128','-fno-tree-vectorize','-fno-math-errno',
                    '-DSPEED_KERNEL','-std=c++17',str(cpp),'-shared','-static-libgcc','-static-libstdc++','-o',str(cpp.with_suffix('.dll'))],cwd=ROOT,check=True)
@lru_cache(None)
def library(prec):
    dll=WORK/('four_'+prec+'.dll')
    if not dll.exists()or any((ROOT/'src'/n).stat().st_mtime>dll.stat().st_mtime for n in ['v20cms_four.cpp','v20cms_four.py','v20sing_eval.cpp','v20sing_fkernel.cpp']):build(prec)
    f=ct.CDLL(str(dll))
    dp=np.ctypeslib.ndpointer(dtype='float64',flags='C_CONTIGUOUS')
    f.cfour.argtypes=[ct.c_int,dp,dp];f.cfour.restype=None
    return f
def sample(p,prec='double'):
    p=np.ascontiguousarray(p,dtype='float64')
    v=np.empty((len(p),7))
    library(prec).cfour(len(p),p,v)
    return v
def chart(x,split=1):
    a,b,h,u,v=x.T
    r=1-a*a;t=r*b;l=r*(1-b)
    D=a*np.sqrt((1+r)*(1+t-l)*(1-t+l))
    jac=8*a*t*l*r*D
    U=((1-r)*(1+r)+2*t*l+D*(2*h-1))/2
    V=((1-r)*(1+r)+2*t*l-D*(2*h-1))/2
    G=np.hypot(t*l,D*np.sqrt(h*(1-h)))
    c=D*np.sqrt(h*(1-h))/G;s=t*l/G
    for sign,T in [(1,s/(1+c)),(-1,c/(1+s))]:
        if split:
            entries=[(T*u,u*v,T*u),(T*u*v,u,T*u)]
        else:
            entries=[(T*u,T*u*v,T*T*u),(T*u*v,T*u,T*T*u),(T*v,T+(1-T)*u,T*(1-T))]
        for f,k,j in entries:
            val=8/np.pi*jac*j*(1-k*k)/((1+f*f)*(1+k*k)**2)
            yield np.column_stack([l,U,V,c,s,f*sign,k]),val
def h4c(n,kind='GL',split=1,precision='mixed',smooth=()):
    tic=time.time();count=0;rows=[];peak=0.;rr=0
    if isinstance(n,int):n=(n,)*5
    for x,w in grid(n,kind):
        block=[]
        for i in smooth:
            y=x[:,i]*np.pi
            w=w*np.sin(y)*np.pi/2
            x[:,i]=.5-.5*np.cos(y)
        for p,j in chart(x,split):
            val=sample(p,'long' if precision=='long'else'double')
            if precision=='mixed':
                bad=(val[:,6]<2e-9)|(~np.isfinite(val).all(axis=1))|(np.max(abs(j[:,None]*val[:,:4]),axis=1)>4)
                if bad.any():
                    rr+=int(bad.sum());val[bad]=sample(p[bad],'long')
            if not np.isfinite(val).all():raise ArithmeticError('nonfinite 4-body point')
            q=val[:,:6]*j[:,None]
            peak=max(peak,float(np.max(abs(q))))
            count+=len(q);block.append(w@q)
        rows.append(sum(block))
    b,f,g,h,m,c=map(float,np.sum(rows,axis=0))
    return dict(orders=n,smooth=list(smooth),split=split,kind=kind,precision=precision,B=b,F=f,GP=g,GQ=h,H4=b+f+g,H4global=b+f+h,
            phase=m,unitC=c,peak=peak,rescued=rr,calls=count,seconds=time.time()-tic)
if __name__=='__main__':
    guard()
    rows=[]
    for n in [4,6,8,10]:
        r=h4c(n);rows.append(r);save('_four',rows)
        print(r,flush=True)
