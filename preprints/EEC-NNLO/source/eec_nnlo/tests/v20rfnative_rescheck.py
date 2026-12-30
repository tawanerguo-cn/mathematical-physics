"""Cauchy/finite-difference test of the S descendant without digamma expansions."""
from collections import defaultdict
from mpmath import mp
from v20rfamix_base import rows,denominator
from v20rfnative_res import exception
from v20input import results
import sympy as sy
import json

def coefficients():
    terms=defaultdict(list)
    for I,J,l,P in rows('S'):
        if I!=(7,13):continue
        for c,j,x,d,v,q,o in P:
            if exception(x,d):terms[x[1],d[0]+d[2]-1].append((c,j,o,mp.mpf(v)/q))
    def raw(b,rho):
        # P(b,rho) multiplies dr/r^(1-rho). Neither angular bubble is expanded.
        G=mp.gamma
        base=4*mp.exp(-3*mp.euler*b)*G(1-b)*G(1-2*b)/((1+b)*b**3)
        w0=G(-b)*G(1+b)*G(b)/G(1+2*b)
        v0=G(1+2*b)*G(-2*b)
        w=G(1+rho-b)*G(b-rho)*G(b)/(G(1+rho)*G(2*b-rho))
        F=base*w/(w0*v0*denominator('S',b,rho))
        beta=mp.beta(2*b-rho,6+6*b-rho)
        out=defaultdict(mp.mpc)
        for (x,n),T in terms.items():
            v=G(1+2*b+n-rho)*G(-2*b-n+rho)
            y=F*v*beta*mp.beta(x+3+n+4*b-rho,4-x+4*b)
            for c,j,o,z in T:out[c]+=y*b**j*rho**o*z
        return out
    n=36;r=mp.mpf('1e-20')
    data=defaultdict(mp.mpc)
    for i in range(n):
        b=mp.mpf('.02')*mp.expjpi(2*mp.mpf(i)/n)
        A=raw(b,r);B=raw(b,-r)
        for c in A:
            for j in range(-5,1):
                data[c,'rho_pole',j]+=(A[c]+B[c])/(2*n*b**j)
                data[c,'resonant_contact',j]+=(A[c]-B[c])/(2*r*n*b**j)
    return data

def verify():
    mp.dps=75
    ref=json.loads((results/'v20rfnative_1_S.json').read_text(encoding='utf8'))['values']
    checks=coefficients()
    diffs=[]
    for (c,kind,j),z in checks.items():
        w=mp.mpf(str(sy.N(sy.sympify(ref[str(c)][kind][str(j)]),60)))
        diffs.append(abs(z-w)/(1+abs(w)))
    assert len(checks)==48 and max(diffs)<mp.mpf('1e-19'),max(diffs)
    print('S Cauchy test',len(checks),'scaled error',mp.nstr(max(diffs),6))
if __name__=='__main__':verify()

