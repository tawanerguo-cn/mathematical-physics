"""Global analytic summation from finite power-log jets, with no moving centre.

Input row m lists the coefficients of z^(m-1) in order of increasing log z.
Each diagonal layer only needs rows through m. Integer jets below use
d**j*j! times ordinary Taylor coefficients. Theta(0)=1/d.
"""
from math import factorial,comb
from flint import fmpq as Q,arb,ctx
from pathlib import Path
import sympy as sp
import json

RES=Path(__file__).resolve().parents[1]/'results'
def load(stem):return json.loads((RES/('v20'+stem+'.json')).read_text(encoding='utf8'))

def jets(m,N,d=8192,p=2):
    """Row k = d^k k! [u^k] (d theta(u))^m log^l(d theta(u)), l=0,...,p."""
    if not (m>=0 and d>=2 and N>=0 and p>=0):raise ValueError
    z=(0,)*(p+1)
    a=(1,)+z[1:];b=c=z
    yield a
    for k in range(N):
        A=(4*d-4)*m+(d-4)*k
        B=d*k*((d-4)*(k-1)-(4*d-4)*m)
        C=-d**3*k*(k-1)*(k-2)
        t=tuple(A*x+B*y+C*z0+((4*d-4)*l*(a[l-1]-d*k*b[l-1])if l else 0)
                for l,(x,y,z0)in enumerate(zip(a,b,c)))
        a,b,c=t,a,b
        yield a

def angle(z,d):
    """Only for real 0<z<1. Use an arb as input for interval arithmetic."""
    x=((d-1)*z/(1-z)).sqrt()
    return (x-1)/(x+1)

def element(x):
    """Convert an exact expression in pi, log(2) and ordinary zeta to Arb."""
    if isinstance(x,(arb,Q,int)):return arb(x)
    if isinstance(x,str):x=sp.sympify(x,rational=True)
    if isinstance(x,float):return arb(Q(*x.as_integer_ratio()))
    if x.is_Rational:return arb(Q(int(x.p),int(x.q)))
    if x is sp.pi:return arb.pi()
    if x.func==sp.zeta and x.args[0].is_Integer:return arb(int(x.args[0])).zeta()
    if x.func==sp.log:return element(x.args[0]).log()
    if x.is_Pow and x.exp.is_Integer:return element(x.base)**int(x.exp)
    if x.is_Add:return sum(map(element,x.args),arb(0))
    if x.is_Mul:
        v=arb(1)
        for t in x.args:v*=element(t)
        return v
    raise ValueError(('unsupported constant; pass an arb enclosure',x))

def shifted(row,d,m,exact=False):
    """P(L-log d)/d^m."""
    a=list(map(sp.sympify if exact else element,row))
    u=-sp.log(d)if exact else -arb(d).log()
    den=sp.Integer(d)**m if exact else arb(d)**m
    return [sum(a[j]*comb(j,i)*u**(j-i)for j in range(i,len(a)))/den for i in range(len(a))]

def contributions(rows,d=8192,J=None,exact=False):
    """Y_m is the full m-th transformed row truncated after w^J."""
    if J is None:J=len(rows)-1
    if J<0:raise ValueError('nonempty input required')
    inv=[sp.S.One if exact else arb(1)]
    for i in range(1,J+1):inv.append(inv[-1]/(d*i))
    for m,row in enumerate(rows):
        a=shifted(row,d,m,exact)
        ans=[]
        for i,v in enumerate(jets(m,J,d,len(a)-1)):
            y=inv[i]*sum(u*t for u,t in zip(a,v)if t)
            ans.append(sp.expand(y) if exact else y)
        yield ans

def polynomial(rows,d=8192,J=None,exact=False):
    """Full square partial sum for J=len(rows)-1. Also works for a rectangular budget."""
    if J is None:J=len(rows)-1
    q=[sp.S.Zero if exact else arb(0)]*(J+1)
    for v in contributions(rows,d,J,exact):
        q=[a+b for a,b in zip(q,v)]
    return q

def at(w,p):
    s=p[-1]
    for a in reversed(p[:-1]):s=a+w*s
    return s

def layers(rows,d=8192,exact=False):
    """P_k(w)-P_{k-1}(w), polynomials of degree at most k."""
    q=[sp.S.Zero if exact else arb(0)]*len(rows)
    for k,v in enumerate(contributions(rows,d,exact=exact)):
        q=[x+y for x,y in zip(q,v)]
        yield v[:k]+[q[k]]

def partial(z,rows,d=8192,J=None,digits=32):
    """Finite arithmetic only. Does not add a mathematical truncation bound."""
    if not rows:raise ValueError('missing rows')
    k=max(len(rows),J or 0)
    with ctx.workdps(max(ctx.dps,digits+50+k)):
        arg=element(z)
        if not(0<arg<1):raise ValueError('z outside (0,1)')
        return at(angle(arg,d),polynomial(rows,d,J))/arg

def log_bound(d,rho):
    """|log theta| on |w|<=rho, principal analytic branch."""
    if not 0<rho<1:raise ValueError(rho)
    return arb(d).log()-4*(1-rho).log()
def z_bound(d,rho):return ((1+rho)/(1-rho))**2/d

def tails(d,w,M,J,rho,r,R,local,global_bound):
    """Absolute analytic error for z*C, before arithmetic-roundoff enclosure.

    local[l] >= R^m |c_{m-1,l}| for every omitted m.
    global_bound >= max |z C(z)| on |w|=r.  The small circle has radius rho.
    """
    w,rho,r,R=map(element,(w,rho,r,R))
    zmax=z_bound(d,rho)
    q=zmax/R
    if not(0<rho<1 and 0<=abs(w)<r<1 and 0<q<1):raise ValueError((w,rho,r,q))
    L=log_bound(d,rho)
    K=at(L,list(map(element,local)))
    v=abs(w)/rho
    if v<1 or v>1:
        geom=(1-v**(J+1))/(1-v)
    else:
        geom=(J+1)*v.max(arb(1))**J
    inner=K*q**(M+1)*geom/(1-q)
    t=abs(w)/r
    outer=element(global_bound)*t**(J+1)/(1-t)
    return inner.abs_upper(),outer.abs_upper()

def rows_exact(col,N=1):
    """Complete stored rows from n=-1 to n=N-1, including physical log powers."""
    if col=='Fff':
        a=load('ffcol')['coefficients']
        if N>len(a)-1:raise ValueError('generate more Fff rows with v20ffcol')
        return [a[str(n)]for n in range(-1,N)]
    if col not in ('FFF','FFA','FAA','FFf','FAf','S','nf5'):raise KeyError(col)
    path='rjoin' if N>0 else 'rjoin_lead'
    a=load(path)['coefficients']
    if N>len(a)-1:raise ValueError('requested degree exceeds the fully integrated physical rows')
    return [a[str(n)][col]['log']for n in range(-1,N)]

def composed(rows,d=8192,J=None):
    """Ball evaluation via Taylor shift and composition at a series of valuation one."""
    from flint import arb_series as Series,arb_poly as Poly
    if not rows:raise ValueError('missing rows')
    if J is None:J=len(rows)-1
    if J<0 or d<2:raise ValueError((d,J))
    cap=ctx.cap
    try:
        ctx.cap=max(2,J+1)  # a zero series at precision one has FLINT valuation -1
        u=Series([0,1])
        den=Series([d,4-2*d,d])
        t=arb(1)/d
        v=(4*(d-1)*t*u)/den
        L=2*(1+u).log()-den.log()
        y=Series([])
        for row in reversed(list(zip(*rows,strict=True))):
            a=Poly(list(map(element,row)))
            f=a(Poly([t,1]))
            y=y*L+Series(f.coeffs())(v)
        return [y[k]for k in range(J+1)]
    finally:ctx.cap=cap
