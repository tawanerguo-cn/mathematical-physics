"""Intermediate matrix checkpoints for local bounded single-axis runs."""
from v20rayform import *
import gzip
from pathlib import Path
from functools import lru_cache

prefix=Path(__file__).resolve().parents[1]/'build'/'v20jetF13'
prefix.mkdir(parents=True,exist_ok=True)

def write(name,A):
    path=prefix/(name+'.gz')
    m,n=next(iter(A.values())).nrows(),next(iter(A.values())).ncols()
    with gzip.open(path,'wt',encoding='ascii',compresslevel=1)as f:
        print(m,n,len(A),file=f)
        for k,v in A.items():
            print(*k,'|',*(f'{i*n+j}:{x}'for i,l in enumerate(v.tolist())for j,x in enumerate(l)if x),file=f)

def read(name):
    path=prefix/(name+'.gz')
    @lru_cache(5000)
    def val(s):return Q(s)
    A={}
    with gzip.open(path,'rt',encoding='ascii')as f:
        m,n,count=map(int,next(f).split())
        for line in f:
            k,r=line.split('|')
            v=zero(m,n)
            for item in r.split():
                j,t=item.split(':')
                v[divmod(int(j),n)]=val(t)
            A[tuple(map(int,k.split()))]=v
    assert len(A)==count
    return A
