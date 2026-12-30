"""Dlog antenna coordinates on the projected five-point angular moduli."""
from itertools import combinations
from functools import lru_cache
from pathlib import Path
import numpy as np,time,ctypes as ct,subprocess
from v20np5fa_spin import build,root,work
def adjacent(i,j):return (j-i)%5 in (1,4)
def chart(m,n,k,i,j,t,side,energy,split,ref):
    r,s,x,y=np.eye(4,dtype=int)
    if not t:
        if split==1:x=x+y
        if split==2:y=y+x
    else:
        if split==1:s=s+x
        if split==2:x=x+s
        if split==3:s=s+y
        if split==4:y=y+s
        s=s+r
        if energy:r,s=s,r
    val=np.zeros(4,dtype=int);sup=val.copy()
    if not t:
        e=[(i,(i+(1 if side&1 else -1))%5,x),(j,(j+(1 if side&2 else -1))%5,y)]
    else:
        q,p=(j,i)if side else (i,j)
        l,h=(q-1)%5,(p+1)%5
        a,b,c={1:(x+y,y,0*x),2:(x,0*x,y),3:(0*x,y,x+y),
               4:(y,x+y,0*x),5:(0*x,x+y,y)}[t]
        if side and t<4:
            if t!=3:a=a-x;sup+=x
            if t!=1:c=c-(x if t==3 else y);sup+=x if t==3 else y
        e=[(l,q,a),(q,p,b),(p,h,c)]
    for u,v,d in e:
        if {u,v}=={0,4}:val-=d;sup+=d
        else:val+=d
    for l,w in ((i,r),(j,s)):
        if l in (0,4):sup+=w
        else:val+=2*w
    act=sum(1<<j for j in range(4)if not sup[j])
    assert all(v>0 or w>0 for v,w in zip(val,sup))
    return (m,n,k,i,j,t,side,energy,split,ref,act,*val)
@lru_cache(None)
def cells(fold=True,splitenergy=True):
    rows=[]
    for m,n in combinations(range(5),2):
        mirror=(4-n,4-m)
        if fold and (m,n)>mirror:continue
        h=2 if fold and (m,n)<mirror else 1
        for k in range(5):
            if k in (m,n):continue
            i,j=[l for l in range(5)if l not in (m,n,k)]
            if not adjacent(i,j):
                for side in range(4):
                    a=(i+(1 if side&1 else -1))%5
                    b=(j+(1 if side&2 else -1))%5
                    for sh in ((1,2)if a==b else (0,)):
                        rows.append(chart(m,n,k,i,j,0,side,0,sh,h))
                continue
            if (j-i)%5!=1:i,j=j,i
            for t in range(1,6):
                for side in range(2):
                    u,v=(j,i)if side else(i,j)
                    for energy in range(2):
                        if not splitenergy:sh=(0,)
                        elif t in (1,2)and not energy or t==3 and energy:sh=(1,2)
                        elif t==2 and energy:sh=(3,4)
                        else:sh=(0,)
                        for a in sh:rows.append(chart(m,n,k,u,v,t,side,energy,a,h))
    return np.array(rows,np.int32)
@lru_cache(None)
def engine(long=False):
    if not long:h=build('real',extra=('v20np5fa_n4.hpp',))
    else:
        src=root/'src/v20np5fa_real.cpp'
        path=work/'v20np5fa_real_long.dll'
        work.mkdir(exist_ok=True,parents=True)
        if not path.exists()or any(f.stat().st_mtime>path.stat().st_mtime for f in (src,root/'src/v20np5fa_spin.hpp',root/'src/v20np5fa_n4.hpp')):
            subprocess.run(['g++','-shared','-std=c++17','-O3','-march=native','-fno-math-errno','-DLONG','-Isrc',
                            str(src),'-o',str(path)],cwd=root,check=True)
        h=ct.CDLL(str(path))
    D,V,I=ct.c_double,ct.c_void_p,ct.c_int
    h.fasum.argtypes=[D,V,I,I,V,V,D,D,D,I,I]
    h.farecords.argtypes=[D,V,I,V,V,D,I]
    h.fasum.restype=h.farecords.restype=None
    return h
def record(z,c,x,cut=1/64,long=False,mode=0):
    c=np.ascontiguousarray(c,dtype=np.int32);x=np.ascontiguousarray(x,dtype=np.float64)
    assert c.size==15 and x.shape[1]==7
    y=np.zeros((len(x),51))
    engine(long).farecords(z,c.ctypes.data,len(x),x.ctypes.data,y.ctypes.data,cut,mode)
    return y
def evaluate(z,c,x,cut=1/64,tiny=1e-30,power=2.5,mode=1,split=False,long=False):
    c=np.ascontiguousarray(c,dtype=np.int32).reshape(-1,15)
    x=np.ascontiguousarray(x,dtype=np.float64)
    assert x.shape[1]==7 and 0<z<1 and 0<=cut<1/9
    y=np.zeros((len(x),16 if split else 1,5))
    engine(long).fasum(z,c.ctypes.data,len(c),len(x),x.ctypes.data,y.ctypes.data,tiny,power,cut,mode,split)
    return y if split else y[:,0]
if __name__=='__main__':
    from collections import Counter
    d=cells()
    print(len(d),Counter(map(tuple,d[:,:2])),Counter(d[:,10]),flush=True)
    rng=np.random.default_rng(301)
    x=rng.random((24,7))
    engine()
    t=time.perf_counter();y=evaluate(.5,d,x)
    print('time',time.perf_counter()-t,'mean',y.mean(0),'std',y.std(0),flush=True)
