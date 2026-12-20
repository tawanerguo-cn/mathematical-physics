"""Labelled four-dimensional qgg moment with the analytic (ab yz/x²)^nu tilt."""
from functools import lru_cache
from pathlib import Path
import json
import sympy as s
from v20edgeB2 import z as r, X, Y, P, Z2, Z3, Z4, integrate
from v20puretri_kernel import verify

ROOT=Path(__file__).resolve().parents[1]


def weights():
    h=1-r
    k0=-X
    k1=-X-s.Rational(3,2)+2*r-r**2/2
    k2=-(1+4*r+r**2)*X-3*(1-r**2)
    return k0/h+k2/h**3, k1*(1/h**2+1/h**3), -r*k1/h**2


def expansions():
    h=1-r
    li2=Z2-P-X*Y
    f0=[1,0,li2]
    f1=[1,-Y,li2+Y**2]
    f2=[1,-Y+r/h,li2+Y**2-Y-(2*Y+1)*r/h]
    tilted=[f2[0],f2[1]-f2[0],f2[2]-f2[1]+2*f2[0]]
    return f0,f1,tilted


@lru_cache(None)
def interior():
    blocks=list(zip(weights(),expansions()))
    w=[sum(K*F[i] for K,F in blocks) for i in range(3)]
    # Endpoint -4 log(r)-6 contributes only to the two poles.
    w[0]+=4*X+6
    return [s.Integer(4),s.Integer(-6)]+[
        integrate(sum(w[i-j]*X**j/s.factorial(j)for j in range(i+1))/r)
        for i in range(3)]


def values():
    v=interior()
    # B(nu,nu)/(4 nu) = Gamma(1+nu)^2/Gamma(1+2nu)/(2 nu²)
    g=[1,0,-Z2,2*Z3,Z2**2/2-7*Z4/2]
    return [s.expand(sum(v[i-j]*g[j] for j in range(i+1))/2)for i in range(5)]


def write():
    assert verify()
    v=values()
    out=dict(values=list(map(str,v)),powers=list(range(-4,1)),interior=list(map(str,interior())),
             decimals=[str(x.evalf(40))for x in v],normalization='single q leg, 1/2! included')
    (ROOT/'results/v20puretri.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf-8')
    print(out,flush=True)


if __name__=='__main__':
    write()
