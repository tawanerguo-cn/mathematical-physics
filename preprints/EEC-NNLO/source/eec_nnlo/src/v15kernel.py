"""Universal angular kernel for any v4moments.rrblocks row.
At fixed positive simplex r and positive u_I (count repeated masks ONCE).
Return numerator-contracted integrand without r and u measures, N5 or row weight.
Exact rational source algebra followed by one variable Gauss functions.
"""
from v8trace import C,edges,Q,rrblocks
from mpmath import mp
from math import factorial,prod
from itertools import product
from functools import lru_cache
from pathlib import Path
import json
def det(m):
    if len(m)==1:return m[0][0]
    return sum((-1)**j*t*det([a[:j]+a[j+1:] for a in m[1:]]) for j,t in enumerate(m[0]))
def polys(pair,r,u):
    a,b=pair
    I=[j for j in range(5) if j not in pair]
    w={e:g+sum(z for mask,z in u.items() if all((mask>>i)&1 for i in e)) for e,g in zip(edges,C.gens())}
    def y(i,j):return w[tuple(sorted([i,j]))] if i!=j else 0
    l=[y(a,i) for i in I];d=[y(b,i) for i in I]
    P=[[(1+sum(y(i,k)*v for k,v in zip(I,r)) if i==j else 0)-y(i,j)*t for j,t in zip(I,r)]for i in I]
    D=det(P);T=D*(1+sum(x*z for x,z in zip(l,r)))*(1+sum(x*z for x,z in zip(d,r)))
    V=det([row+[z]for row,z in zip(P,l)]+[[-x*z for x,z in zip(d,r)]+[y(a,b)]])
    return D,T,V
def val(x):return mp.mpf(int(x.numerator))/int(x.denominator)
def jets(pair,r,u,N):
    # Only coefficients hit by a derivative in the actual trace are needed.
    polys0=polys(pair,r,u);zero=(0,)*10
    v=[p.to_dict() for p in polys0]
    D,T,V=[a.pop(zero,0) for a in v]
    @lru_cache(None)
    def expand(e):
        if not any(e):return {(0,0,0):Q(1)}
        out={}
        # ordinary polynomial product, not divided powers. Pick first nonzero family.
        for j,d in enumerate(v):
            for f,a in d.items():
                if any(x>y for x,y in zip(f,e)):continue
                for m,b in expand(tuple(y-x for x,y in zip(f,e))).items():
                    if any(m[:j]):continue
                    key=tuple(x+int(i==j) for i,x in enumerate(m))
                    out[key]=out.get(key,0)+a*b
        return out
    out={}
    for e,c in N.terms():
        fac=c*(-1)**sum(e)*prod(factorial(j)for j in e)
        for key,z in expand(tuple(e)).items():out[key]=out.get(key,0)+fac*z
    return (D,T,V),{m:w for m,w in out.items() if w}
def evaluate(data,z,h,moment=False):
    (D,T,V),terms=data
    D,T,V=map(val,(D,T,V))
    eta=2*h+1
    x=1-V/T
    a=(mp.gamma(2*h)/mp.gamma(h))**3*mp.gamma(eta)**2/(2*mp.gamma(h)*mp.gamma(6*h))
    @lru_cache(None)
    def integral(j,k):
        m=j+k
        if moment and not V:
            # At V(0)=0 cancel every (1-z*t) from the T hits before projection.
            from v18rv import unit
            b=6*unit(h,k,k)/mp.beta(eta,4*h-1)
            return b*mp.rf(eta,m)*(-1)**m/(factorial(j)*factorial(k)*T**m)
        # (1-z*t)^j is NOT (1-t)^j. Expand in powers of z*t.
        b=0
        for l in range(j+1):
            p=k+l
            A=[eta+m,eta+p];B=[6*h+p]
            if moment:
                g=6*mp.beta(h+1+p,h+1)*mp.hyper(A+[h+1+p],B+[2*h+2+p],x)
            else:
                g=(z*(1-z))**(h-1)*z**p*mp.hyp2f1(*A,*B,z*x)
            b+=(-1)**l*mp.binomial(j,l)*mp.rf(eta,p)/mp.rf(6*h,p)*g
        return b*mp.rf(eta,m)*(-1)**m/(factorial(j)*factorial(k)*T**m)
    return a*D**(eta-h)*T**(-eta)*mp.fsum(val(w)*mp.binomial(eta-h,i)*integral(j,k)/D**i for (i,j,k),w in terms.items())
def original(pair,r,u,z,h):
    # Independent W quadrature using the original, unscaled determinant.
    a,b=pair;I=[j for j in range(5)if j not in pair]
    r=mp.matrix(list(map(val,r)));u={k:val(x) for k,x in u.items()}
    lam=(1-z)/z;eta=2*h+1
    def f(t):
        if t<mp.mpf("1e-13"):return 0
        W=lam/t
        def w(i,j):return 1+(1+W)/W*sum(x for mask,x in u.items() if mask>>i&1 and mask>>j&1)
        L=mp.matrix([[w(i,j) if i!=j else 0 for j in I]for i in I]);c=r*W
        P=mp.eye(3)+mp.diag(list(L*c))-L*mp.diag(list(c))
        d=mp.matrix([w(b,i)for i in I]);l=mp.matrix([w(a,i)for i in I])
        C0=w(a,b)+mp.fdot(d,mp.diag(list(c))*mp.lu_solve(P,l))
        return W**(2*h)*((1+W)/W)**2*mp.det(P)**(-h)*C0**(-eta)*(1-t)**(4*h-2)/t
    pref=(mp.gamma(2*h)/mp.gamma(h))**3*mp.gamma(eta)/(2*z**3*mp.gamma(h)*mp.gamma(4*h-1))
    return pref*lam**(h-1)*mp.quad(f,[0,1])
def run():
    mp.dps=36
    r=[Q(2,9),Q(3,9),Q(4,9)]
    z=mp.mpf('.71');h=mp.mpf('1.27')
    rows=[]
    for src in ['RRg','RRq','RRi','RRs']:
        c,w,ext,N=next(rrblocks(src))
        u={k:Q(i+1,3) for i,k in enumerate(sorted(set(ext)))}
        for pair in [(0,1),(0,2)]:
            scalar=jets(pair,r,u,C.constant(1))
            err=abs(evaluate(scalar,z,h)/original(pair,r,u,z,h)-1)
            assert err<1e-27
            J=jets(pair,r,u,N)
            row=dict(src=src,pair=list(pair),ext=ext,ratio=str(J[0][2]/J[0][1]),nonzero=len(J[1]),error=float(err),trace=str(evaluate(J,z,h)))
            print(row,flush=True);rows.append(row)
    (Path('results')/'v15kernel.json').write_text(json.dumps(rows,indent=1)+'\n')
if __name__=='__main__':run()
