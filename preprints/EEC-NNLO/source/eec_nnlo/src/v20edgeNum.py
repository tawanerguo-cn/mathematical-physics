"""Scalar H. Independent coordinates, Gaussian sums and elementary kernel test."""
from pathlib import Path
import json
import subprocess
import os

from scipy.special import roots_legendre
import numpy as np
import mpmath as mp
from functools import lru_cache

ROOT=Path(__file__).resolve().parents[1]
BUILD=ROOT/'build'/'nasoft'
SRC=ROOT/'src'/'v20edgeNum.cpp'
EXE=BUILD/('v20edgeNum.exe' if os.name=='nt' else 'v20edgeNum')


def build(ext=False):
    BUILD.mkdir(exist_ok=True, parents=True)
    exe=EXE.with_stem('v20edgeNumExtended') if ext else EXE
    if not exe.exists() or exe.stat().st_mtime_ns<SRC.stat().st_mtime_ns:
        subprocess.run(['g++','-std=c++17','-O3','-march=native','-fno-math-errno',
                        *(['-DEXTENDED'] if ext else []),str(SRC),'-o',str(exe)],check=True)
    return exe


@lru_cache(None)
def nodes(n):
    with mp.workdps(40):
        t,w=mp.gauss_quadrature(n,"legendre")
        return list(zip(t,w))


@lru_cache(None)
def grid(n,deg,ext=False):
    if ext:
        with mp.workdps(40):
            rows=[]
            for x,w in nodes(n):
                x,w=(x+1)/2,w/2
                if deg>1:
                    x,w=1-(1-x)**deg,w*deg*(1-x)**(deg-1)
                elif deg<0:
                    d=-deg
                    w*=(x*(1-x))**(d-1)/mp.beta(d,d)
                    x=mp.betainc(d,d,0,x,regularized=True)
                rows.extend([mp.nstr(x,30),mp.nstr(w,30)])
            return str(n)+' '+' '.join(rows)
    x,w=roots_legendre(n)
    x,w=(1+x)/2,w/2
    if deg>1:
        x,w=1-(1-x)**deg,w*deg*(1-x)**(deg-1)
    elif deg<0:
        d=-deg
        # Normalized polynomial with d-fold zeros on both sides.
        from scipy.special import betainc,beta
        x,w=betainc(d,d,x),w*(x*(1-x))**(d-1)/beta(d,d)
    return str(n)+' '+' '.join('%.17g %.17g'%p for p in zip(x,w))


def run(table,ext=False):
    exe=build(ext)
    f='\n'.join(table)+'\n'
    result=subprocess.run([str(exe)],input=f,text=True,capture_output=True,check=True)
    vals=list(map(float,result.stdout.split()))
    assert len(vals)==len(table) and np.all(np.isfinite(vals))
    return result.stdout.split() if ext else vals


def entry(n,deg=(3,3,3,-3,-3),alt=False,ext=False):
    if isinstance(n,int):
        n=(n,)*5
    assert len(n)==len(deg)==5
    return str(int(alt))+' '+' '.join(grid(k,d,ext) for k,d in zip(n,deg))


def kernel_test():
    samples=[10.**(j/4) for j in range(-60,61)]
    values=run(['2 %.17g'%x for x in samples])
    with mp.workdps(55):
        def exact(x):
            x=mp.mpf(x)
            return 2-3*((1+x)*mp.log1p(x)-mp.polylog(2,-x))/x
        errors=[abs(exact(x)-y)/(1+abs(exact(x))) for x,y in zip(samples,values)]
    return float(max(errors))


def beta_prefix(N=2,M=2):
    """Rational lower sum for -H. The two geometric factors use M terms each."""
    from flint import fmpz_mpoly_ctx,fmpq
    from math import comb
    if M<1 or N<0:
        raise ValueError((N,M))
    R=fmpz_mpoly_ctx.get(('a','b','t','y','v'))
    a,b,t,y,v=R.gens()
    h=1-a*b
    P=1-b+(1-a)*b*(1-v)
    p=1-b+(1-a)*b*t*(1-v)
    W=1-a*b*t*(1-v)
    J=1-t+t*y*v
    D=h+a*b*(1-t)*(1-y)
    C=D**4*P*W
    Q=a*y*v*p*p
    E=Q+(1-a)*P*W*J
    # Keep (1-a)^2 y^2(1-y)(1-t) outside all polynomials.
    base=h*p*p*sum((1-C)**i for i in range(M))

    def moment(poly):
        val=fmpq(0)
        for (i,j,k,l,m),coeff in poly.terms():
            d=(i+1)*(i+2)*(i+3)*(j+1)*(k+1)*(k+2)*(l+3)*(l+4)*(m+1)
            val+=fmpq(2*coeff,d)
        return val

    pieces=[4*moment(base)]
    harmonic=fmpq(0)
    for j in range(1,N+1):
        harmonic+=fmpq(1,j)
        bj=fmpq(1,j+1)+fmpq(1,(j+1)**2)-harmonic/(j*(j+1))
        numerator=base*Q**j*sum(comb(j+i-1,i)*(1-E)**i for i in range(M))
        pieces.append(3*bj*moment(numerator))
    assert all(q>0 for q in pieces)
    return sum(pieces)


def beta_bound(N,M,tau):
    """Rational remainder bound proved in derivations/v20edgeNum.md."""
    from fractions import Fraction as F
    tau=F(tau)
    if not 0<tau<=1 or M<1 or N<0:
        raise ValueError((N,M,tau))
    Hn=sum(F(1,k) for k in range(1,N+1))
    return (F(1,8*(N+1)**2)+tau*(4+3*Hn)/4
            +F(7,12)*(1/(1+M*tau**6)+N/(M*tau**4)))


def archive():
    from decimal import Decimal
    from fractions import Fraction as F
    obj=dict(scope="H only, I=7,13,15, x=1, no external prefactor",
             rows=[],kernel_max_scaled=kernel_test(),beta=[])
    for N,M in [(0,1),(1,2),(2,2)]:
        val=beta_prefix(N,M)
        obj["beta"].append(dict(N=N,M=M,minus_H_partial=str(val),decimal=float(val)))
    for alt,d,orders in [(True,(-3,)*5,[16,20,24]),(False,(3,3,3,-3,-3),[16,20,24]),
                         (False,(4,4,4,-4,-4),[20,24,28])]:
        vals=run([entry(n,d,alt,True) for n in orders],ext=True)
        row=dict(variables="original" if alt else "bounded",degree=d,n=orders,H=vals)
        row["last_absolute_change"]=float(abs(F(vals[-1])-F(vals[-2])))
        obj["rows"].append(row)
    refs=[F(item['H'][-1]) for item in obj["rows"]]
    obj["spread"]=float(max(refs)-min(refs))
    obj["estimate"]=format(Decimal(obj["rows"][-1]["H"][-1]),'.17f')
    obj["precision"]="Convergence comparison only. The beta bound applies separately."
    assert obj["spread"]<1.e-12 and obj["kernel_max_scaled"]<3.e-15
    dest=ROOT/'results'/'v20edgeNum.json'
    dest.write_text(json.dumps(obj,indent=2)+'\n',encoding='utf-8')
    return obj


if __name__=='__main__':
    print(json.dumps(archive(),indent=2))
