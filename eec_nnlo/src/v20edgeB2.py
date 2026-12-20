"""Cubic and first-order logarithmic corrections on the s=0 face of I_*."""
from functools import lru_cache
from collections import Counter, defaultdict
import json
from pathlib import Path

import mpmath as mp
import sympy as s
from v20edgeB import z, X, Y, P, Z2, Z3, primitive

Q,U=s.symbols('Q U')  # Li_3(1-z), Li_3(z)
Z4=s.zeta(4)
S=Z3+Z2*X-X*P-X**2*Y/2-U  # Li_{2,1}(1-z)
a=1-z


@lru_cache(None)
def A(n,p=0,q=0):
    if p+q<2:
        return primitive(n,p,q)
    if n==1:
        return {(2,0):-X**3/3,(1,1):X*(Z2-P-X*Y)+Z3-U,
                (0,2):-X*Y**2-2*Y*P+2*Q}[p,q]
    h=(z**(1-n)-1)*X**p*Y**q
    if p:
        h+=p*(A(n,p-1,q)-A(1,p-1,q))
    if q:
        h-=q*sum(A(j,p,q-1) for j in range(1,n))
    return s.expand(h/(n-1))


def C(p,q):
    return {(0,0):Y**2-Z2+P,(0,1):Y**3/2-Y*(Z2-P)+Z3-Q,
            (1,0):-Y*P+Q-S}[p,q]


@lru_cache(None)
def B(n,p=0,q=0):
    """A with the extra weight log(1-z/v)."""
    if n==1:
        return {(0,0):-P-X*Y,(1,0):U-Z3-Z2*X,
                (0,1):A(1,0,2)+Z2*X-X*P-2*S}[p,q]
    h=(z**(1-n)-1)*Y if not (p or q) else s.S.Zero
    if p:
        h+=p*(B(n,p-1,q)-z**(1-n)*B(1,p-1,q))
    if q:
        h+=q*((z**(1-n)-1)*C(p,q-1)-sum(B(j,p,q-1)for j in range(1,n)))
    h-=sum(z**(j-n)*A(j,p,q) for j in range(2,n+1))
    return s.expand(h/(n-1))


def J(n,kind='plain'):
    def g(i,p=0,q=0):
        if kind=='logg':
            return X*A(i,p,q)-A(i,p+1,q)
        return (B if kind=='log1g' else A)(i,p,q)
    def d(p,q):
        return g(n+1,p,q)-g(n,p,q)
    m=g(n)
    h=m+d(0,1)+2*g(n,1)
    out=[m,-h,h-d(0,2)/2+2*d(1,1)]
    if kind=='plain':
        out.append(h-d(0,2)/2+d(0,3)/6+2*d(1,1)-d(1,2)
                   +2*g(n,2)+2*d(2,1))
    return s.Matrix(out)


def jtab(kind='plain'):
    return z*(J(3,kind)-z*J(4,kind))


def theta(f):
    return -a*(s.diff(f,z)+s.diff(f,X)/z+s.diff(f,P)*X/a-s.diff(f,Q)*P/a)


@lru_cache(None)
def poly(k):
    if k<0:
        return theta(poly(k+1))
    return [a/z,-X,P,Q][k]


@lru_cache(None)
def harmonic(k,j):
    if k<0:
        return theta(harmonic(k+1,j))
    if k==0:
        return poly(j)/z
    return {(1,1):P+X**2/2,(2,1):Q+S,(1,2):Q-X*P-2*S}[k,j]


def R(k,kind='plain'):
    def diff(f,i):
        return f(i-2)-f(i)
    c=s.factorial(k)*z**3/(6*a**2)
    if kind=='plain':
        return c*diff(poly,k)
    t=R(k+1)-X*R(k)
    h=-diff(lambda p:harmonic(p,1),k)
    if kind=='logr':
        for j in range(2,k+2):
            h+=diff(lambda p:s.zeta(j)*poly(p)-harmonic(p,j),k+1-j)
    elif kind=='log1r':
        h+=s.harmonic(3)*diff(poly,k)-poly(k-1)+poly(k)
    else:
        raise ValueError(kind)
    return t+c*h


def d2_kernel():
    """The -2 log(v)^2 A term, A=3 log(1+rz), after w averaging."""
    return -6*R(1)*z*(A(3,2,0)-z*A(4,2,0))


def kernel(kind):
    def pair(r='plain',g='plain'):
        j=jtab(g)
        return s.Rational(9,2)*R(2,r)*j[0]+3*R(1,r)*j[1]+R(0,r)*j[2]
    if kind=='cubic':
        j=jtab()
        return (-s.Rational(9,2)*(R(3)*j[0]+R(2)*j[1])-3*R(1)*j[2]
                +R(0)*j[3]+d2_kernel())
    if kind in ('logg','log1g'):
        return pair(g=kind)
    return pair(r=kind)


@lru_cache(None)
def shuffle(x,y):
    if not x or not y:
        return Counter({x+y:1})
    d=Counter()
    for i,t in shuffle(x[1:],y).items(): d[x[:1]+i]+=t
    for i,t in shuffle(x,y[1:]).items(): d[y[:1]+i]+=t
    return d


@lru_cache(None)
def end(w):
    if not w:
        return s.S.One
    if len(w)==1:
        return s.S.Zero
    if w[0]==1 or w[-1]==0:
        a,b=(w[:1],w[1:]) if w[0]==1 else (w[-1:],w[:-1])
        d=shuffle(a,b)
        return -sum((n*end(u) for u,n in d.items() if u!=w),s.S.Zero)/d[w]
    return {(0,1):Z2,(0,0,1):Z3,(0,1,1):Z3,
            (0,0,0,1):Z4,(0,0,1,1):Z4/4,(0,1,0,1):3*Z4/4,(0,1,1,1):Z4}[w]


@lru_cache(None)
def reflect(w):
    d={():end(w)}
    if w:
        for t,c in reflect(w[1:]).items():
            d[(1-w[0],)+t]=-c
    return {u:c for u,c in d.items() if c}


@lru_cache(None)
def expand_word(i,j,k,l,m):
    tab=[{(0,):1},{(1,):-1},reflect((0,1)),reflect((0,0,1)),{(0,0,1):1}]
    row={():s.S.One}
    for n,f in zip((i,j,k,l,m),tab):
        for _ in range(n):
            out=defaultdict(int)
            for w,c in row.items():
                for u,b in f.items():
                    for word,d in shuffle(w,u).items():
                        out[word]+=c*b*d
            row=out
    return row


@lru_cache(None)
def series0(w,n,j):
    """Coefficient of z^n log(z)^j at z=0."""
    if n<0 or j>len(w):
        return s.S.Zero
    if not n:
        return 1/s.factorial(j) if w==(0,)*j else s.S.Zero
    if not w:
        return s.S.Zero
    t=w[1:]
    p=series0(t,n,j) if w[0]==0 else sum((series0(t,i,j)for i in range(n)),s.S.Zero)
    return (p-(j+1)*series0(w,n,j+1))/n


@lru_cache(None)
def moment(n,w):
    """FP integral z^n H_w(z), same endpoint cutoff for each monomial."""
    if n==-1:
        return end((0,)+w)
    k=n+1
    h=end(w)-series0(w,-k,0)
    if w:
        t=w[1:]
        if not w[0]:
            h-=moment(n,t)
        else:
            h-=end((1,)+t)
            if k>0:
                h+=sum(moment(j,t)for j in range(k))
            else:
                h-=sum(moment(j,t)for j in range(k,0))
    return h/k


@lru_cache(None)
def rational(f):
    d=defaultdict(int)
    for t in s.Add.make_args(s.apart(s.cancel(f),z)):
        u=t.as_powers_dict()
        l,m=map(int,(u[z],u[z-1]))
        assert not l or not m
        c=s.cancel(t/z**l/(z-1)**m)
        assert not c.has(z)
        d[bool(m),l+m]+=c*(-1 if m%2 else 1)
    return d


def integrate(f):
    total=s.S.Zero
    for u,v in s.Poly(s.cancel(f),X,Y,P,Q,U).terms():
        for (rev,n),c in rational(v).items():
            for w,b in expand_word(*u).items():
                term=sum(t*moment(n,k)for k,t in reflect(w).items()) if rev else moment(n,w)
                total+=c*b*term
    return s.expand(total)


@lru_cache(None)
def components():
    return {k:integrate(kernel(k)) for k in ('cubic','logr','logg','log1r','log1g')}


def values():
    v=components()
    return dict(cubic=v['cubic'],
                slope=s.expand(v['logr']+4*v['logg']-3*v['log1r']+6*v['log1g']),
                cutoff=s.expand(v['log1r']-v['log1g']))


def g_moments(logu):
    """Three g integrals, by partial fractions at g=-u. Avoid high-u cancellation."""
    with mp.workdps(mp.mp.dps+max(0,int(6*logu/mp.log(10)))+12):
        u=mp.exp(logu)
        w=1+u
        L=mp.log1p(u)
        j={-1:L-logu}
        t={-1:mp.polylog(2,-1/u)-mp.polylog(2,1/w)}
        s0={-1:(L**2-logu**2)/2}
        for k in (-4,-3,-2,0,1):
            m=k+1
            j[k]=(w**m-u**m)/m
            s0[k]=(w**m*L-u**m*logu-j[k])/m
        for k in (-4,-3,-2,0,1):
            m=k+1
            t[k]=-mp.fsum(j[i]*(u**(m-1-i)+w**(m-1-i))
                           for i in range(min(m,0),max(m,0)))/abs(m)
        coeff=defaultdict(int)
        for i,c in enumerate((1,4,6,4,1)):
            coeff[i-4]+=w*c*(-u)**(4-i)
            coeff[i-3]-=c*(-u)**(4-i)
        def combine(tab):
            return mp.fsum(c*tab[k] for k,c in coeff.items())
        g0,gs,gc=map(combine,(j,t,s0))
        return g0,logu*g0+6*gs-3*gc,gc-gs


def quadrature(step='0.04',xmax='4.8',dps=75,direct=False):
    """u=r g separates g and v at fixed u. Tensor-product DE quadrature."""
    with mp.workdps(dps):
        h=mp.mpf(step)
        n=int(mp.nint(mp.mpf(xmax)/h))
        uu=[]
        vv=[]
        for j in range(-n,n+1):
            x=j*h
            y=mp.pi*mp.sinh(x)
            jac=h*mp.pi*mp.cosh(x)
            t=mp.exp(y)
            v=t/(1+t)
            q=1/(1+t)
            ell,d=-mp.log1p(t),-mp.log1p(1/t)
            m1=-1-ell/t
            m2=2+(2*ell-ell**2)/t
            m3=-6+(-6*ell+3*ell**2-ell**3)/t
            p=m1-2*d
            b=m2/2-2*d*m1
            c=-m3/6+d*m2-2*d**2*m1
            uu.append((t,y,jac*t))
            vv.append((v,jac*q,jac*v**5*q**2,d+ell,p,b,c,2*d**2))
        cubic=slope=cutoff=mp.mpf(0)
        for u,logu,dx in uu:
            g0=gs=gc=f1=f2=mp.mpf(0)
            if not direct:
                g0,gs,gc=g_moments(logu)
            for v,dv,dg,lg,p,b,c,d2 in vv:
                # The g and v integrations share only the abscissae.
                if direct:
                    s0=u+v
                    weight=dg/s0**4
                    ls=mp.log(s0)
                    g0+=weight
                    gs+=weight*(logu+6*lg-3*ls)
                    gc+=weight*(ls-lg)
                uv=u*v
                A=3*mp.log1p(uv)
                df=dv*(1+uv)
                f1+=df*((A/2+p)*A+b)
                f2+=df*(c-A*(b+d2+A*(p/2+A/6)))
            cubic+=dx*g0*f2
            slope+=dx*gs*f1
            cutoff+=dx*gc*f1
        return dict(cubic=cubic,slope=slope,cutoff=cutoff)


def raw_integral(step=0.12,xmax=3.6):
    """Unexpanded four-dimensional integral. No w moments or transformed g kernel."""
    import numpy as np
    from math import fsum
    n=round(xmax/step)
    t=step*np.arange(-n,n+1,dtype=float)
    p=np.pi*np.sinh(t)
    jac=step*np.pi*np.cosh(t)
    r=np.exp(p)
    x=r/(1+r)
    q=1/(1+r)
    dr=jac*r*q**4
    dg=jac*(x*q)**2
    dw=jac*x*q
    dv=jac*q
    v=x[None,:]
    w=x[:,None]
    # Use complements if either endpoint rounds to 1 in double precision.
    wv=w*v
    logwv=np.where(wv<.5,np.log1p(-np.minimum(wv,.5)),
                   np.log(q[None,:]+v*q[:,None]))
    D=np.log(v)
    gv=x[:,None,None]*v
    measure=dg[:,None,None]*dw[:,None]*dv
    def row(r0):
        u=r0*gv
        L=3*np.log1p(u)+logwv
        return np.sum(measure*(1+u)*(-L**3/6+D*L**2-2*D**2*L))
    return fsum(a*row(r0) for r0,a in zip(r,dr))


def main():
    tab=values()
    record=dict(components={k:str(v)for k,v in components().items()},
                values={k:str(v)for k,v in tab.items()},
                decimal={k:str(v.evalf(65))for k,v in tab.items()},checks=[],
                minus_2D2A=str(integrate(d2_kernel())),raw_checks=[])
    print(record['values'],flush=True)
    for h in (.15,.12):
        raw=raw_integral(h)
        err=abs(raw-float(tab['cubic']))
        record['raw_checks'].append(dict(step=h,xmax=3.6,method='unexpanded L, 4D DE',
                                         cubic=raw,absdiff=err))
        print(record['raw_checks'][-1],flush=True)
        assert err<1e-9
    with mp.workdps(75):
        for h,direct,level in [('0.05',True,17),('0.03',False,34)]:
            data=quadrature(h,direct=direct)
            err={k:abs(data[k]-mp.mpf(str(tab[k].evalf(75)))) for k in tab}
            check=dict(step=h,xmax='4.8',dps=75,g_method='DE' if direct else 'partial_fractions',
                       numerical={k:mp.nstr(x,65)for k,x in data.items()},
                       absdiff={k:mp.nstr(e,8)for k,e in err.items()})
            print(check,flush=True)
            assert max(err.values())<mp.mpf(10)**(-level)
            record['checks'].append(check)
    out=Path(__file__).resolve().parents[1]/'results'/'v20edgeB2.json'
    out.write_text(json.dumps(record,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')


if __name__=='__main__':
    main()
