"""Exact rational small-angle four-leg tree and UV coefficients."""
from functools import lru_cache
from collections import defaultdict
from hashlib import sha256
from pathlib import Path
import gzip,json
from flint import fmpq as Q,fmpq_poly as P
from v20vseries import RES,COLORS,BASIS,evaluate_rows,iterate as _iterate,sum_row as _sum_row
RAW=('G_F','G_A','D_q','E_0')
FULL_BASIS=(*BASIS,'log2','log2^2','log2^3','zeta2*log2','log2^4','zeta2*log2^2','zeta3*log2','Li4(1/2)')
SRC=RES/'v20four_k.json.gz'
def assemble(rows):
    out=defaultdict(P)
    for (b,c,k,j),p in rows.items():
        weights={'G_F':(0,11,0,-4,0,0),'G_A':(0,0,11,0,-4,0),
               'D_q':(0,0,0,0,11,-4),'E_0':(0,11,Q(-11,2),-4,2,0)}[c]
        for h,w in zip(COLORS,weights):
            if w:out[b-1,h,k,j]+=w*p/Q(3)
    return dict(out)
def general(nmax,verbose=False):
    """Raw tree coefficients through nmax in all twelve endpoint constants."""
    from v20vseries_uvint import integrate
    from v20vseries_uvred import reduce
    if not isinstance(nmax,int)or nmax < -1:raise ValueError('integer n >= -1 required')
    vals=integrate(nmax,verbose)
    t=defaultdict(lambda:[Q(0)]*(nmax+2))
    for (c,b,k,n),r in vals.items():
        for j,w in reduce(r).items():
            assert 0<=j<len(FULL_BASIS),(j,w)
            t[b,RAW[c],k,j][n+1]=Q(w.numerator,w.denominator)
    return {k:P(a)for k,a in t.items()}
def exact(nmax,verbose=False):
    r=general(nmax,verbose)
    if any(j>3 for b,c,k,j in r):
        raise ArithmeticError('additional endpoint constants survive, use general(nmax)')
    return r
def tree_value(t,z,nmax):
    row={(b,COLORS[RAW.index(c)],k,j):p for (b,c,k,j),p in t.items()}
    return evaluate_rows({(b-1,c,k,j):p for (b,c,k,j),p in row.items()},z,nmax,'z',46)[1:,:4].T
def save(nmax,path):
    r=exact(nmax,True)
    a=dict(scope='B4 raw before UV, b=-epsilon. Records [b,color,k,j,A], A[n+1] rational, log(z)^k.',basis=BASIS,colors=RAW,powers=[-2,-1,0,1],nmax=nmax,
           sha256=sha256(SRC.read_bytes()).hexdigest(),
           records=[[*key,list(map(str,v.coeffs()))]for key,v in sorted(r.items())])
    path.write_bytes(gzip.compress(json.dumps(a,separators=(',',':')).encode(),mtime=0))
    return r

CACHE=RES/'v20vseries_uv32.json.gz'
@lru_cache(2)
def cached(path=CACHE):
    t=json.loads(gzip.decompress(path.read_bytes()))
    assert t['sha256']==sha256(SRC.read_bytes()).hexdigest()and tuple(t['colors'])==RAW
    return t['nmax'],{(b,c,k,j):P([Q(q)for q in a])for b,c,k,j,a in t['records']}

def accelerated(rows,nmax):
    """Formal x=z/(1+sqrt(1-z))^2 expansion with L=log(4x)/2."""
    from flint import fmpq_series as S,ctx
    from math import comb
    old=ctx.cap
    try:
        ctx.cap=nmax+3
        x=S([0,1])
        z=4*x/(1+x)**2
        d=(1+x)**2/4
        t=-(1+x).log()
        logs=[S([1]),t,t*t,t**3]
        out=defaultdict(P)
        for (b,c,k,j),p in rows.items():
            a=S(p.coeffs())(z)*d*(2**k)
            for r in range(k+1):
                out[b,c,r,j]+=P((a*logs[k-r]).coeffs()).truncate(nmax+2)*comb(k,r)
        return {k:p for k,p in out.items()if p}
    finally:ctx.cap=old

def table(nmax=32,coordinate='z',tree=False):
    """Default UV cut, b^-3..0. tree=True selects four raw B4 rows instead."""
    if nmax< -1 or coordinate not in ('z','x'):raise ValueError
    for path in (CACHE,RES/'v20vseries_uv8.json.gz'):
        if path.exists()and cached(path)[0]>=nmax:
            r={k:p.truncate(nmax+2)for k,p in cached(path)[1].items()}
            break
    else:r=exact(nmax)
    if not tree:r=assemble(r)
    return r if coordinate=='z'else accelerated(r,nmax)

def coefficient(n,b_power=None,color=None,log_power=None,coordinate='z'):
    import numpy as np
    from v20vseries import POWERS
    if not isinstance(n,int)or n< -1:raise ValueError('integer n >= -1 required')
    y=np.full((5,7,5,4),Q(0),dtype=object)
    for (b,c,k,j),p in table(n,coordinate).items():y[b+4,COLORS.index(c),k,j]=p[n+1]
    return y[tuple(slice(None)if v is None else axis.index(v)for v,axis in
                   zip((b_power,color,log_power),(POWERS,COLORS,tuple(range(5)))))]
def iterate(z,b_power,nmax=32,coordinate='z',digits=40):
    return _iterate(z,b_power,nmax,coordinate,digits,rows=table(nmax,coordinate))
def sum_row(z,b_power,nmax=32,coordinate='z',digits=40):
    return _sum_row(z,b_power,nmax,coordinate,digits,rows=table(nmax,coordinate))
def evaluate(z,nmax=32,coordinate='z',digits=40):
    return evaluate_rows(table(nmax,coordinate),z,nmax,coordinate,digits)
def tree(z,nmax=32,coordinate='z',digits=40):
    rows=table(nmax,coordinate,True)
    t={(b-1,COLORS[RAW.index(c)],k,j):p for (b,c,k,j),p in rows.items()}
    return evaluate_rows(t,z,nmax,coordinate,digits)[1:,:4].T
def weighted(z,nmax=32,degree=6,*,tree=False,digits=40):
    """Reexpand (1-x)^degree times the spectrum. Divide back after truncation."""
    from mpmath import mp
    if not isinstance(degree,int)or degree<0:raise ValueError('degree must be nonnegative')
    d=P([1,-1])**degree
    r={key:p.mul_low(d,nmax+2)for key,p in table(nmax,'x',tree).items()}
    if tree:r={(b-1,COLORS[RAW.index(c)],k,j):p for (b,c,k,j),p in r.items()}
    with mp.workdps(digits+14):
        z=mp.mpf(str(z))
        if not 0<z<1:raise ValueError('open angle required')
        x=z/(1+mp.sqrt(1-z))**2
        a=evaluate_rows(r,z,nmax,'x',digits)/(1-x)**degree
        return a[1:,:4].T if tree else a
if __name__=='__main__':save(32,CACHE)
