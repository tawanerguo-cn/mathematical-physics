"""Analytic all-mass PP interference of the CF^2 Tf nf coefficient.

Two-variable Chebyshev series with exact log moments and an optional certified
remainder. Returns the residue and the finite part before the MSbar local shift.
"""
from v20ab_hbound import ROOT,norm,tail
from flint import arb,fmpq,ctx
from math import factorial
from functools import lru_cache
import time,json

@lru_cache(None)
def moments(n):
    out=[]
    for k in range(n):
        m=[fmpq(0) for _ in range(6)]
        c=1
        for i in range(k+1):
            for p in range(4):m[p]+=fmpq(c*(-1)**p*factorial(p),(i+1)**(p+1))
            if i:
                m[4]+=fmpq(c,i)
                m[5]-=fmpq(c,i*i)
            c=c*(-2)*(k-i)*(k+i)//((2*i+1)*(i+1))
        out.append(m+[fmpq(1)])
    return out

def grid(n):
    # DCT-II dual weights for log^i(x), plus-prescribed log^j(x)/x, and x=0.
    co=[(arb(i)/(2*n)).cos_pi() for i in range(4*n)]
    v=[[arb(t)*(2 if k else 1)/n for t in row] for k,row in enumerate(moments(n))]
    out=[]
    for i in range(n):
        c=[co[(k*(2*i+1))%(4*n)] for k in range(n)]
        out.append(((1-co[2*i+1])/2,tuple(sum(x*y for x,y in zip(c,r)) for r in zip(*v))))
    return out

def load(z,side):
    # Dense Horner arrays in X and t after the z substitution.
    # Outer variable is X on A, B and t on C.
    data=json.loads((ROOT/'data/v20ab_hpol.json').read_text(encoding='utf-8'))
    out=[]
    zp=[z**i for i in range(25)]
    for key in ('1','La','Lb','Ls','Lu','C','Ra','Rb'):
        g=data[key]
        groups={}
        for i,j,k,c in g['terms']:
            if side==2:i,j=j,i
            d=groups.setdefault(j,{})
            d[i]=d.get(i,0)+c*zp[k]
        w=[[groups[j].get(i,arb(0)) for i in range(max(groups[j]),-1,-1)] if j in groups else [arb(0)]
            for j in range(max(groups),-1,-1)]
        out.append(w)
    return out

def horner(row,x):
    y=row[0]
    for v in row[1:]:y=y*x+v
    return y

def reduce(polys,x):
    return [[horner(row,x) for row in f] for f in polys]

def evaluate(z,q,side,p,r,polys,li2one):
    """Return prefactor times [1, log p, log^2 p, log r, log p log r], then L_contact."""
    e=1-z
    half=arb(1)/2
    X=q*p*(r if side==2 else 1)
    D=1-z*X
    Y=(1-X)/D
    if side==0:t=r/2;s=1-t
    else:s=p*(r if side==1 else 1)/2;t=1-s
    g=z*X*Y
    d=1-g
    R=1-g*t
    A=1-z*Y*t;B=1-z*X*t
    x=X*t;y=Y*t
    a=1-y;b=1-x;u=s*R
    a0=a if side==0 else (r/2+e*q*t/D if side==1 else half+e*q*r*t/D)
    x0=X if side==0 else (q if side==1 else q*r)
    pref=q*(half/s if side==0 else 1)*(x0*Y/(a0*b))**2*d/(3*D*R)
    c,la,lb,ls,lu,h,va,vb=[horner(row,X if side==2 else t) for row in polys]
    inv=1/D
    W=[arb(1)]
    for i in range(9):W.append(W[-1]*inv)
    c*=W[6]/(A*B*d**2)
    la*=W[4]*b/(A*A)
    lb*=W[2]*a/(B*B)
    ls*=W[7]/d**4
    lu*=W[9]/(A*A*B*B*d**4)
    h*=W[7]*a*b/d**5
    va*=W[3]*b
    vb*=W[2]*a
    Lb=b.log();La=a0.log()
    if side==0:
        # Only ln S contains formal logarithms in A.
        Ls=(z*q*Y/4).log()
        Lu=u.log()
        T=(s/R).log()
        C=2*(t.polylog(2)-(g*t).polylog(2))
        Ra=y.polylog(2)-(x*A/a).polylog(2)
        Rb=x.polylog(2)-(y*B/b).polylog(2)
        L=ls+h*T+va*(La-Lu/2)+vb*(Lb-Lu/2)
        V=c+la*La+lb*Lb+lu*Lu+L*Ls+h*C+va*Ra+vb*Rb
        return (pref*V,pref*L,0,2*pref*L,0),arb(0)
    # B & C use Li2 reflection identities, extracting log p and log r.
    Ls=(z*q*Y*t*t).log()
    Lu=(R/2).log()
    T=(half/R).log()
    Lt=t.log();Ly=y.log()
    C=2*(li2one-s.polylog(2)-half.log()*Lt-(g*t).polylog(2))
    Ra=li2one-a.polylog(2)-La*Ly
    Rb=x.polylog(2)-li2one+(u/b).polylog(2)+(Lu-Lb)*(y*B/b).log()
    yr=(y*B/b).log()
    if side==1:
        xr=(q*t*A/a0).log()
        Ra+=-li2one+(u/a).polylog(2)+(Lu-La)*xr
    else:
        Ra-=(x*A/a).polylog(2)
    # First collect all terms multiplying ln S=Ls+log p+[C] log r.
    W0=ls+h*T+va*(La-Lu/2)+vb*(Lb-Lu/2)
    Wp=h+(va-vb)/2
    Wr=h-(va+vb)/2 if side==1 else 0
    V=c+la*La+lb*Lb+lu*Lu+h*C+va*Ra+vb*Rb+W0*Ls
    Vp=la+lu-2*h*Lt-va*Ly+vb*yr+W0+Wp*Ls
    Vr=lu-2*h*Lt+va*xr+vb*yr+Wr*Ls if side==1 else W0
    return (pref*V,pref*Vp,pref*Wp,pref*Vr,pref*(Wr if side==1 else Wp)),(d/2).log()

def solve_chart(z,side,n,scales=(1,1)):
    q=1/(1+(1-z).sqrt())
    table=grid(n)
    M=load(z,side)
    Z2=arb.pi()**2/6
    k,l=map(lambda x:arb(str(x)),scales)
    ly=l.log()
    outer=[];inner=[]
    for x,w in table:
        dx=k+(1-k)*x
        a=-dx.log()
        # Absorb the Jacobian and log p = log x - log dx.
        h=k/(dx*dx)
        outer.append((x/dx,(w[0]*h,(w[1]+a*w[0])*h,
               (w[2]+a*(2*w[1]+a*w[0]))*h,
               (w[3]+a*(3*w[2]+a*(3*w[1]+a*w[0])))*h)))
        dy=l+(1-l)*x
        tau=-dy.log()
        h=l/dy if side==1 else l/(dy*dy)
        inner.append((x/dy,tau,[v*h for v in w]))
    pole=arb(0)
    fp=arb(0)
    for p,w in outer:
        P=reduce(M,1-p/2 if side==2 else q*p)
        for r,tau,y in inner:
            (c,l,l2,h,m),offset=evaluate(z,q,side,p,r,P,Z2)
            c+=tau*h
            l+=tau*m
            c0=c*w[0]+l*w[1]+l2*w[2]
            c1=h*w[0]+m*w[1]
            if side==1:
                pole+=c0*y[6]
                fp+=c0*y[4]+c1*y[5]+((offset-ly)*c0+c*w[1]+l*w[2]+l2*w[3])*y[6]
            else:fp+=c0*y[0]+c1*y[1]
    return pole,fp

def run(z,spec,dps=75,goal='1e-18',verbose=True):
    with ctx.workdps(dps):
        z=arb(str(z))
        start=time.time();out=[]
        pole=arb(0);fp=arb(0);eps=arb(0)
        for side,entry in enumerate(spec):
            rho,m=entry[:2]
            scales=tuple(entry[2:]) or (1,1)
            if m:
                rho=arb(str(rho))
                M=norm(z,side,rho,m,scales)
                n=12
                while not tail(rho,n,M,side)<arb(goal):n+=4
                err=tail(rho,n,M,side)
            else:
                n=rho
                M=err=arb(0)
            a,b=solve_chart(z,side,n,scales)
            if not a.is_finite() or not b.is_finite():raise ArithmeticError('unresolved interval')
            pole+=a;fp+=b;eps+=err
            out.append(dict(sector='ABC'[side],n=n,rho=float(rho) if m else None,arcs=m,
                scales=list(scales),norm=M.str(10),tail=err.str(12),pole=a.str(35),fp=b.str(35)))
            if verbose:print('ABC'[side],n,a.str(20),b.str(20),time.time()-start,flush=True)
        certified=all(t[1] for t in spec)
        limit=pole+arb(0,eps);constant=fp+arb(0,eps)
        local=constant-5*limit/3
        return dict(z=float(z),sectors=out,certified=certified,pole=limit.str(24),fp=constant.str(24),
                    with_local=local.str(24),elapsed=time.time()-start)
if __name__=='__main__':
    import sys
    z=sys.argv[1] if len(sys.argv)>1 else '.5'
    if len(sys.argv)>2:
        n=int(sys.argv[2])
        spec=[(n,0)]*3
    else:spec=[('3.0',48),('2.3',48),('2.3',48)]
    print(run(z,spec))
