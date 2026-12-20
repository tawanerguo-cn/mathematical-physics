"""Exact dyadic shape moments after the full five-particle recoil-energy integral.

The reference path uses rational Wick tensors and real logarithms of algebraic
numbers. Arb controls arithmetic only, not the truncation error. No samples or
random numbers enter the exact summands.
"""
from pathlib import Path
from functools import lru_cache
from itertools import product
from math import isqrt,comb,prod
from flint import arb,arb_poly,ctx,fmpq as Q
from v20sing_radial import radial,shape,ROOT
import time,json
CHANNELS=('same','cross','qg')
BASE=(Q(2,5),Q(3,5),Q(2,5),Q(4,9),Q(3,7),Q(5,8))
SHIFT=(Q(1,4),Q(1,3),Q(1,4),Q(1,3),Q(1,3),Q(1,4))
def qangle(z):
    if isinstance(z,Q):return z
    from fractions import Fraction
    a=Fraction(str(z))
    return Q(a.numerator,a.denominator)
def bratio(z,ell):
    """Rational b scale with 0 <= 1-b/sqrt(z/(1-z)) < 2^(-ell-8)."""
    a=z/(1-z);n=int(a.p);d=int(a.q)
    j,k=isqrt(n),isqrt(d)
    if j*j==n and k*k==d:return Q(j,k)
    scale=2**(ell+8)*(1+isqrt(d//n))
    return Q(isqrt(n*scale*scale//d),scale)
def direction(u,v,sign=1):
    """Stereographic pair in the plane; u/(1-u) is polar tan(theta/2)."""
    b=u/(1-u);D=v*v+(1-v)**2
    return b*(1-2*v)/D,sign*b*2*v*(1-v)/D

def primitives(x,axis):
    """Zeroth and first primitive moments, additive constants immaterial."""
    t=arb(x)
    if axis<2:return t*t,2*t**3/3
    den=t*t+(1-t)**2
    if axis in (2,4):
        return t*t/den,t**3/den-t/2-den.log()/4
    f=2*(2*t-1).atan()/arb.pi()
    return f,f/2+den.log()/(2*arb.pi())
def axisrule(z,axis,ell):
    if ell==0:
        yield (BASE[axis]*(bratio(z,0)if axis==0 else 1),arb(1))
        return
    m=1<<(ell-1);h=SHIFT[axis]
    scale=bratio(z,ell)if axis==0 else Q(1)
    r=arb(scale)/(arb(z)/(1-z)).sqrt()if axis==0 else arb(1)
    for j in range(m):
        a=Q(j,m);b=Q(j+1,m)
        x=a+h/m;y=b-h/m
        l,v=primitives(a,axis);u,w=primitives(b,axis)
        W,U=u-l,w-v
        p=(y*r*W-U)/((y-x)*r)
        yield x*scale,p
        yield y*scale,W-p
def weak(total,d=6):
    if d==1:
        yield (total,)
        return
    for j in range(total+1):
        for tail in weak(total-j,d-1):yield (j,*tail)
def terms(z,level):
    """Smolyak product formula; no unevaluated quadrature weights."""
    z=qangle(z)
    if not(0<z<1 and isinstance(level,int)and level>=0):raise ValueError
    @lru_cache(None)
    def rule(j,k):return tuple(axisrule(z,j,k))
    for l in range(max(0,level-5),level+1):
        coeff=Q((-1)**(level-l)*comb(5,level-l),2)
        for powers in weak(l):
            for entries in product(*(rule(i,k)for i,k in enumerate(powers))):
                u,w=zip(*entries)
                weight=coeff*prod(w)
                for sign in (1,-1):
                    yield (*u,sign),weight
def angles(z,key):
    bx,L,ku,kv,cu,cv,side=key
    K=direction(ku,kv);C=direction(cu,cv,side)
    return shape(z,bx,*C,*K,L)
def root_moment(n,d):
    """Hermite partial fractions on positive r, with real negative poles."""
    if not n:return arb(0)
    u=arb_poly(n);v=arb_poly(d)
    total=arb(0);rem=arb(0)
    for p,k in d.factor()[1]:
        if p.degree()==1:roots=(arb(-p[0]/p[1]),)
        else:
            assert p.degree()==2
            disc=p[1]**2-4*p[0]*p[2]
            assert disc>0
            b=arb(p[1])+arb(disc).sqrt()
            roots=(-2*p[0]/b,-b/(2*p[2]))
        for alpha in roots:
            t=arb_poly([alpha,1]);N=u(t);D=v(t)
            c=[]
            for j in range(k):
                h=N[j]-sum(c[i]*D[k+j-i]for i in range(j))
                c.append(h/D[k])
            rem+=c[-1]
            total+=-(-alpha).log()*c[-1]+sum(c[k-i-1]/((-alpha)**i*i)for i in range(1,k))
    assert rem.contains(0)
    return total
def values(z,key):
    sh=angles(qangle(z),key)
    if any(not v for v in (*sh['real'],*sh['born'])):return (arb(0),)*3
    out=[]
    for c in CHANNELS:
        n,d=radial(sh,c)
        val=root_moment(n,d)
        if not val.is_finite()or val.rel_one_accuracy_bits()<95:
            with ctx.workprec(2*ctx.prec):
                val=root_moment(n,d)
                if not val.is_finite()or val.rel_one_accuracy_bits()<95:raise ArithmeticError((key,c))
        out.append(val)
    return tuple(out)
def exact(z,level=1,bits=440,cache=None):
    """Finite term in the exact moment hierarchy, rounded outwards by Arb."""
    z=qangle(z)
    if cache is None:cache={}
    start=time.time()
    limit=256*2**(level//12)
    with ctx.workprec(bits):
        ans=[arb(0)]*3
        norm=arb(0);clipped=0;count=0
        for key,w in terms(z,level):
            ck=z,key
            if ck not in cache:cache[ck]=values(z,key)
            count+=1;norm+=w
            for i,x in enumerate(cache[ck]):
                if abs(x)>limit:clipped+=1
                ans[i]+=w*x.min(limit).max(-limit)
        assert norm.contains(1)
        return dict(z=str(z),level=level,bits=bits,count=count,limit=limit,clipped=clipped,
                    values={k:x.str(36)for k,x in zip((*CHANNELS,'total'),[*ans,sum(ans)])},
                    seconds=time.time()-start)
if __name__=='__main__':
    import sys
    last=int(sys.argv[1])if len(sys.argv)>1 else 1
    report=dict(scope='Analytic shape moments of the three locally subtracted singlet RR channels. Ball radii concern finite moments only.',points={})
    for z in ('0.5','0.37'):
        memo={};rows=report['points'][z]=[]
        for level in range(last+1):
            row=exact(z,level,cache=memo);rows.append(row)
            print(z,level,row['values']['total'],row['seconds'],flush=True)
            (ROOT/'results/v20srr_moments.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
