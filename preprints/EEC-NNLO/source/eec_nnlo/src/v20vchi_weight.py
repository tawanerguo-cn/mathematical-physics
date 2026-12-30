"""Reduce all 243 fifth-weight GPL endpoints on 0,1,2. No fitted constants."""
import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):os.environ[k]='1'
if __name__=='__main__':
    from v20rfseven_guard import install
    install(890)
from unittest.mock import patch
from functools import cache
from fractions import Fraction
from itertools import product
from pathlib import Path
from math import factorial
import json,time
import sympy as s
from flint import fmpq,ctx,arb
import v20vseries_uvred as uv
from v20vseries_half import mul,plus
from v20backm1rv_moment import BASIS
from v20rfseven_guard import usage
ctx.threads=1
ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'results/v20vchi_weight.json'
L=uv.ln2
Z2,Z3,Z22=uv.ZETA[1:]
Z5={(0,0,0,0,1):-1}
Z23=mul(Z2,Z3)
LI4={(0,0,0,2):-1}
LI5={(0,0,0,0,2):-1}
FIVE=(Z5,Z23,mul(uv.sq,mul(L,uv.sq)),mul(mul(L,uv.sq),Z2),mul(uv.sq,Z3),mul(L,Z22),LI5,mul(L,LI4))
def basis(z2,z3,ln,li4,z5,li5):
    return (z5,z2*z3,ln**5,ln**3*z2,ln**2*z3,ln*z2**2,li5,ln*li4)
B5=basis(s.zeta(2),s.zeta(3),s.log(2),s.polylog(4,s.Rational(1,2)),s.zeta(5),s.polylog(5,s.Rational(1,2)))
FULL=(*BASIS,*B5)
def make():
    start=time.perf_counter()
    with patch.multiple(uv,ZETA=(*uv.ZETA,Z5,Z23),TARGET=(*uv.TARGET,*FIVE),WEIGHT=(*uv.WEIGHT,*(5,)*8)):
        tab=uv.quotient(5)
        assert len(tab)==3**5
        for i,t in enumerate(FIVE,len(BASIS)):assert uv.reduce(t)=={i:1}
        for n in range(1,6):
            for v in uv.identities(n):assert not uv.reduce(v)
        out={''.join(map(str,w)):{str(i):str(q)for i,q in t.items()}for w,t in tab.items()}
    print('rank 243 with eight basis coordinates',round(time.perf_counter()-start,3),usage(),flush=True)
    return dict(scope='Reg G_w(1), letters 0,1,2. Shuffle, stuffle, reversal, distribution and rational elimination.',
         start_index=len(BASIS),basis=[str(i)for i in B5],reduction=out)

def numeric(data,N=196):
    """Check by direct path concatenation at 1/2. Include a rigorous power-series tail."""
    with ctx.workprec(256):
        loghalf=-arb(2).log()
        logs=[loghalf**j/factorial(j)for j in range(6)]
        ref=basis(arb(2).zeta(),arb(3).zeta(),-loghalf,(arb(1)/2).polylog(4),arb(5).zeta(),(arb(1)/2).polylog(5))
        def compute(w):
            if not w:return [[arb(int(i==0))]for i in range(N+1)]
            h=coeff(w[1:]);a=w[0]
            m=len(h[0])
            x=[[arb(0)]*(m+1)for _ in range(N+1)]
            if not a:x[0][1:]=h[0]
            rhs=[arb(0)]*m
            for n in range(1,N+1):
                for k in range(m-1,-1,-1):
                    rhs[k]=(rhs[k]-h[n-1][k])/a if a else h[n][k]
                    x[n][k]=(rhs[k]-x[n][k+1])/n
            return x
        coeff=cache(compute)
        @cache
        def half(w):
            q=coeff(w)if len(w)<5 else compute(w)
            val=arb(0)
            for term in reversed(q):val=val/2+sum(t*l for t,l in zip(term,logs))
            return val+arb(0,2*factorial(len(w)+1)*arb(2)**(-N))
        high=0.
        for w in uv.words(5):
            y=sum((-1)**j*half(tuple(1-a for a in w[:j][::-1]))*half(w[j:])for j in range(6))
            q=data['reduction'][''.join(map(str,w))]
            x=sum(fmpq(v)*ref[int(i)-len(BASIS)]for i,v in q.items())
            err=y-x
            if not err.contains(0):raise ValueError((w,y,x,err))
            high=max(high,float(abs(err).upper()))
        coeff.cache_clear()
        assert high<1.e-48
        print('half-path independent check',high,usage(),flush=True)
        return dict(checked=243,N=N,bits=256,max_difference_ball_upper=high)
@cache
def table():
    d=json.loads(OUT.read_text(encoding='utf8'))
    assert d['basis']==[str(i)for i in B5]and d['start_index']==len(BASIS)
    assert len(d['reduction'])==243
    return {tuple(map(int,w)):{int(i):Fraction(q)for i,q in t.items()}for w,t in d['reduction'].items()}
def reduce(v):
    out={}
    for w,q in v.items():
        if len(w)==5:f=table()[w]
        else:f=uv.quotient(len(w))[w]
        plus(out,f,q)
    return out
if __name__=='__main__':
    d=make()
    d['check']=numeric(d)
    OUT.write_text(json.dumps(d,indent=1)+'\n',encoding='utf8')
