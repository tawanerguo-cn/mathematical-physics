"""Gluon g->gqqbar (CA F) and g->ggg (CA^2) at K2, through e^2.

The finite terms are explicitly endpoint-subtracted, convergent two-dimensional
integrals. Evaluating the regular integrals numerically uses no fitting.
"""
from functools import lru_cache
from pathlib import Path
from math import pi,factorial
import json
import numpy as np
import sympy as s
import scipy.special as sp
from endpoints import _read,CF,CA,F
from v20end_barnes import e,H,evaluate
ROOT=Path(__file__).resolve().parents[1]
t,r=s.symbols('t r')
Y=1-t
v=1-r
x,y=Y*r,Y*v
R=s.Rational

def kernels(c):
    # Cubic angular functions already folded by the symmetric detector.
    # t = spectator in S. In D, t = common leg of the two denominators.
    hq=4*t/Y+Y*(2*r-1)**2+(1-2*e)*Y
    den=(1/(x*(1-x))+1/(y*(1-y)))/2
    if c=='Af':
        f=(1+t**3)/(t*Y)+(t*(y-x)**2-2*x*y*(1+t))/(H*t*Y)
        f+=Y*(1+(1-2*t*Y/H)*den)-hq/2
        g=t*((1-x)**3-x**3-2*t*(1-t-2*x*y)/H)/(x*(1-x))-1-t**2+(t+2*x*y)/H
        return f,g,1-2*r*v/H,(1-2*t*Y/H)/2,-1+2*r*v/H
    if c=='AA':
        f=4*(x*y-1)/Y+(x*y-2)/t+R(3,2)+5*t/2+(1-t*Y)**2*den/t+H*hq/4
        g=t*x*(1-x)*(1-2*y)/(y*(1-y))+x*y-2+t*(1+2*t)/2
        g+=(1+2*t*(1+t))/(2*(1-x)*(1-y))+(1-2*t*(1-t))/(2*x*y)
        return f,g,r*v-2+1/(r*v),(1-t*Y)**2/(2*t*Y),r*v-2+1/(r*v)
    raise KeyError(c)

def pref(k):
    if k=='SS':return 8,[e],[H]
    if k=='PS':return 16,[-e,1+e],[H,H]
    if k=='D':return 8,[1+e,-e,-e],[H,-2*e]
    if k=='constant':return 24,[1+e],[H]
    raise KeyError(k)

def beta_term(k,f,a,b,c,d):
    p,n,q=pref(k)
    return (p*f,n+[a,b,c,d],q+[a+b,c+d])

@lru_cache(None)
def singular(c):
    # Analytically add back the three subtracted edges, and the constant term.
    # k,r use powers [r(1-r)]^j for the SS and D endpoints.
    terms=[]
    for j,f in ([(0,1),(1,-2/H)] if c=='Af' else [(1,1),(0,-2),(-1,1)]):
        terms.append(beta_term('SS',f,-e,3-4*e,2-3*e+j,2-3*e+j))
        terms.append(beta_term('D',-f if c=='Af' else f,-2*e,4-4*e,2-2*e+j,2-2*e+j))
    for j,f in ([(0,R(1,2)),(1,-1/H)] if c=='Af' else [(-1,R(1,2)),(0,-1),(1,R(1,2))]):
        terms.append(beta_term('PS',f,2-3*e+j,2-4*e+j,2-e,-e))
    if c=='AA':terms.append(beta_term('constant',H*(1+e)/2,H,4-4*e,2-3*e,2-3*e))
    a=evaluate(terms,2)
    ref=json.loads((ROOT/'results/v20end_barnes.json').read_text(encoding='utf-8'))
    kq=_read(ref['2']['K'])
    val=s.expand(a+(1 if c=='Af' else -H/2)*kq)
    return s.expand(sum(val.coeff(e,j)*e**j for j in range(-2,3)))

def regular(c):
    f,g,c1,c2,c3=kernels(c)
    return {'SS':Y**2*r*v*(f-c1/t),'PS':t*Y*r*(f-c2/v),'D':Y**3*r*v*(g-c3)/t,
            'PS_phi':t*Y*r*f}

@lru_cache(None)
def vectors(c,reflect):
    d={}
    for label,p in regular(c).items():
        # Coefficients from expanding 1/H once after exact cancellation.
        z=s.cancel((p.subs(r,1-r) if reflect else p)*H)
        num,den=s.fraction(z)
        assert not den.has(e)
        row=[]
        value=0
        for j in range(4):
            value+=num.coeff(e,j)
            rational=s.factor(value/den)
            row.append(s.lambdify([t,r],rational,'numpy'))
        d[label]=row
    return d

Z3=float(s.zeta(3))
def li3(x):
    # Classical trilogarithm on (0,1). Use exp-series near 1.
    lo=x<0.5
    out=np.zeros_like(x)
    u=x[lo]
    val=0.
    for j in reversed(range(1,56)):val=u*(1/j**3+val)
    out[lo]=val
    a=np.log(x[~lo])
    zz=Z3+pi*pi*a/6+a*a*(1.5-np.log(np.maximum(-a,1e-300)))/2
    for j in range(3,20):
        zz+=float(s.zeta(3-j))*a**j/factorial(j)
    out[~lo]=zz
    return out

def hyper(T,R,V):
    # Phi=1+e^2 p2+e^3 p3. R here is the fraction r.
    den=R+T*V
    z=T*V/den
    zb=R/den
    L=np.log1p(T*V/R)
    a=sp.spence(zb)
    b=sp.spence(z)
    H011=Z3-li3(zb)-L*b-L*L*np.log1p(R/(T*V))/2
    p2=-2*a-L*L
    p3=-2*(li3(z)+L*a+H011+L**3/2)
    # At tiny z use the ordinary defining series. This avoids a cancellation
    # against zeta3 as the subtracted 1/(1-r) edge is approached.
    m=z<0.001
    u=-T[m]*V[m]/R[m]
    h=0.
    p2[m]=0.
    p3[m]=0.
    for j in range(1,7):
        p2[m]+=2*u**j/j**2
        p3[m]+=2*u**j/j**2*(1/j-2*h)
        h+=1/j
    return p2,p3

def nodes(n,power):
    a,w=np.polynomial.legendre.leggauss(n)
    a=(a+1)/2
    x=a**power/2
    w=power*a**(power-1)*w/4
    return np.r_[x,1-x],np.r_[1-x,x],np.r_[w,w]

def panels(n,power):
    u,ub,w=nodes(n,power)
    T,V=np.meshgrid(u,u)
    Tb,Vb=np.meshgrid(ub,ub)
    A,B=np.meshgrid(w,w)
    # t=0,r=1 and t=0,r=0 are the two correlated soft endpoints.
    # Use a four-sector split with r or 1-r as the boundary distance.
    for reflect in (False,True):
        for flip in (False,True):
            y=T*V if flip else T
            yb=(Tb+T*Vb) if flip else Tb
            d=T/2 if flip else T*V/2
            yield y,yb,d,reflect,T*A*B/2

@lru_cache(None)
def prefc(name):
    p=evaluate([pref(name)],2)
    return np.asarray([float(p.coeff(e,j)) for j in range(-1,3)])

def integrate(c,n,power=6):
    nums={k:np.zeros(4) for k in ('SS','PS','D')}
    for T,Tb,d,reflect,W in panels(n,power):
        fn=vectors(c,reflect)
        R,V=(1-d,d) if reflect else (d,1-d)
        m1,m2,m3,m4=np.log(T),np.log(Tb),np.log(R),np.log(V)
        logs={'SS':-m1-4*m2-3*(m3+m4),'PS':-3*m1-4*m2-m3-m4,
              'D':-2*m1-4*m2-2*(m3+m4)}
        p2,p3=hyper(T,R,V)
        for name in nums:
            L=logs[name]
            co=[q(T,d) for q in fn[name]]
            if name=='PS':
                base=fn['PS_phi'][0](T,d)
                co[2]=co[2]+base*p2
                co[3]=co[3]+base*p3+fn['PS_phi'][1](T,d)*p2
            for i in range(4):
                y=sum(co[i-j]*L**j/factorial(j) for j in range(i+1))
                nums[name][i]+=np.sum(W*y)
    vals=np.zeros(4)
    for name in nums:
        v=prefc(name)
        vals+=np.convolve(v,nums[name])[:4]
    assert np.all(np.isfinite(vals))
    return vals,nums

def run(ns=((18,6),(26,6),(36,6),(48,6),(48,8))):
    out={}
    row=json.loads((ROOT/'results/v20end_match.json').read_text(encoding='utf-8'))['K2_three_required']['g']
    for c,col in [('Af',CA*F),('AA',CA**2)]:
        base=singular(c)
        vals=[]
        for n,power in ns:
            rest,jets=integrate(c,n,power)
            v=[float(base.coeff(e,-2))]+[float(base.coeff(e,k))+rest[k+1] for k in range(-1,3)]
            residual=[v[k+2]-float(_read(row[str(k)]).coeff(col)) for k in range(-2,2)]
            print(c,n,power,v[-1],residual,flush=True)
            vals.append({'n':n,'power':power,'K':v,'residual_known':residual,'moments':{k:list(d) for k,d in jets.items()}})
        out[c]={'singular_addback_and_t2':str(base),'levels':vals}
    return out

if __name__=='__main__':
    a=run()
    (ROOT/'results/v20endface_nonab.json').write_text(json.dumps(a,indent=2,allow_nan=False)+'\n',encoding='utf-8')
