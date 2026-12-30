"""Bare RV 1+3 angular density, all six pairs of the 304 original rows."""
from collections import defaultdict
from functools import lru_cache
import sys,json
from v20rv_bquad import contour,C,ctx
from v20rv_tkernel import evaluated
from v20rv_boxrun import configs
from v20rv_run import table,point
from v19rv_run import sums,table2,asmp,mp,shape,norm

@lru_cache(None)
def external_table():return table2()

def one(z,b,N,M,taps,limit=15.5):
    z=str(z)
    if not 0<float(z)<1:raise ValueError('requires 0 < z < 1')
    mp.dps=60;ctx.prec=300
    b=C(b)
    vals=evaluated(b,table(),N,[z],sector='all')[z]
    for c,v in contour(b,N,M,taps,z=z,limit=limit).items():vals[c]+=v
    h=1+asmp(b)
    f=shape(h,mp.mpf(z))*norm(h)
    scale=C(str(f.real),str(f.imag))
    for (c,k),v in sums(1+b,N,external_table()).items():vals[c]+=v*scale
    return vals

def evaluate(z,level=1,limit=15.5):
    ctx.prec=300
    n,r,N,M,taps=configs[level]
    out=defaultdict(lambda:[C(0)for j in range(7)])
    for j in range(n//2+1):
        b=point(n,r,j)
        v=one(str(z),b,N,M,taps,limit)
        u=1 if j in (0,n//2)else 2
        for c,w in v.items():
            for i in range(7):out[c][i]+=u*(w*b**(6-i)).real/n
    return {c:[v.real.mid().str(19,radius=False) for v in row]for c,row in out.items()}
if __name__=='__main__':
    z=sys.argv[1]
    level=int(sys.argv[2])if len(sys.argv)>2 else 1
    print(json.dumps(dict(scope='Bare 1+3 RV only, 1824 row/pair combinations, b=-epsilon',z=z,
                    config=configs[level],powers=list(range(-6,1)),values=evaluate(z,level)),indent=1))

