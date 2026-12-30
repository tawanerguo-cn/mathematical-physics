"""Conformal continuation in h for the full, stripped open-angle cuts.
The polynomial pole bounds are certified by v4certificate.py and v4poles.py.
Core extraction test on a raw bubble angular moment, independent of finite J.
"""
from flint import arb,arb_series as A,ctx,fmpq as F,fmpq_poly
from fractions import Fraction
from phase_mom3 import ROOT
from math import prod
import time,json,sys
def bounds(g):
    raw=json.loads((ROOT/'results/v4poles.json').read_text())[g]['bound']
    return {F(k):m for k,m in raw.items()}
square=False
def dim(w):return 16*((1-w)/(1+w))**2 if square else 5*(1-w)/(1+w)
def disk(h):
    if not square:return (5-h)/(5+h)
    q=h.sqrt()
    return (4-q)/(4+q)
def zeros(g):
    return [(disk(arb(k)),m) for k,m in bounds(g).items()]
def balprod(a):
    if not a:return 1
    if len(a)==1:return a[0]
    n=len(a)//2
    return balprod(a[:n])*balprod(a[n:])
def mask(g,w):
    return balprod([(w-x)**m for x,m in zeros(g)])/balprod([(1-x*w)**m for x,m in zeros(g)])
def unmask(g,e):
    # P(w(1-epsilon))=epsilon^order*unit, evaluated without subtraction at a zero.
    h=1-e;w=disk(h)
    order=bounds(g)[F(1)]
    ans=(1/((1+h.sqrt())**2))**order if square else (1/(1+h))**order
    for k,m in bounds(g).items():
        if k!=1:
            s=arb(k).sqrt()
            ans*=((s-h.sqrt())/(s+h.sqrt()))**m if square else ((arb(k)-h)/(arb(k)+h))**m
    return ans
def extract(g,coeff,N,through=1):
    """Return vector for powers -order,...,through of the stripped cut.
    coeff are Taylor coefficients including the Blaschke mask."""
    order=bounds(g)[F(1)];n=order+through+1
    old=ctx.cap;ctx.cap=n
    try:
        e=A([0,1]);w=disk(1-e)
        t=A([0])
        for i in range(N,-1,-1):t=t*w+coeff[i]
        out=t/unmask(g,e)
        return [out[i] for i in range(n)]
    finally:ctx.cap=old
def beta(x,y):return x.gamma()*y.gamma()/(x+y).gamma()
def bubble(h):
    # k=1 PP of second tensor term in RVq Fff, stripped. Use recurrence to
    # cancel (1-h)*Gamma(3h-3) at the exact test point.
    return (-h/3*beta(h+1,h)*((2*h+2).gamma()*(3*h-2).gamma()/(5*h-1).gamma())
          *beta(2*h-1,2*h+2)*(h+1)/(2*(2*h+1)))
def leadtest(N=896,bits=8192):
    ctx.prec=bits;start=time.time();ctx.cap=2
    exact=bubble(1-A([0,1]))
    ctx.cap=N+1;w=A([0,1])
    print('building',N,bits,flush=True)
    p=mask('RV',w)
    print('mask',time.time()-start,flush=True)
    v=bubble(dim(w))
    print('taylor',time.time()-start,flush=True)
    tab=v*p;out={}
    for n in [j for j in (128,256,384,512,640,768,896,1024,1152,1280,1408,1536,1664,1792,1920,2048) if j<=N]:
        t=extract('RV',tab,n)
        high=max(abs(x) for x in t[:-2])
        delta=[abs(t[-2+j]-exact[j]) for j in range(2)]
        print(n,high.str(6),delta[0].str(6),delta[1].str(6),time.time()-start,flush=True)
        out[n]=dict(max_negative=high.str(12),err0=delta[0].str(12),err1=delta[1].str(12),v0=t[-2].str(32),v1=t[-1].str(32))
    data=dict(note='Tests h continuation for a true unregulated bubble moment. Gamma(eps), phase, MS-Born prefactor stripped. All P_RV zeros used. Damping not a tail certificate.',
              bits=bits,exact=[exact[j].str(40) for j in (0,1)],values=out)
    (ROOT/('results/v4continue_square.json' if square else 'results/v4continue.json')).write_text(json.dumps(data,indent=1)+'\n')
if __name__=='__main__':
    square='square' in sys.argv
    leadtest(*[int(x) for x in sys.argv[1:] if x!='square'])
