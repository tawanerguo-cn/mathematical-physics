"""Exact Laurent coefficients of unpartitioned triple-collinear extensions, eta=1."""
from v10ibp import root,json
import sympy as s
b=s.Symbol('b')
Z,V,T=s.symbols('Z2 Z3 Z4')
def expand(p,n=4):
    return s.expand(p).series(b,0,n+1).removeO().expand().subs(Z**2,5*T/2)
def gamma(k):
    return 1+Z*k*k*b**2/2-V*k**3*b**3/3+T*k**4*b**4*s.Rational(9,16)
def inv(q):
    return s.series(1/q,b,0,5).removeO().expand().subs(Z**2,5*T/2)
def masters():
    base=expand(gamma(1)**3*inv(gamma(3))*inv((1+3*b)*(2+3*b)))
    cross=Z-7*V*b+45*T*b*b/2
    gcross=Z-8*V*b+123*T*b*b/4
    B2=expand((3*gamma(1)*gamma(2)/2)**2*inv(gamma(3)**2))
    H=(10+8*b**2*Z-44*b**3*V+190*b**4*T)/9
    C=1+b*b*Z+7*b**4*T/4
    J=(-8*b**2*Z-4*b**3*V-30*b**4*T)/9
    gmain=expand(B2*expand(C*H+J))/b**2
    return dict(base=base,cross=cross,Gcross=gcross,Gmain=gmain)
def num(q):
    return float(q.subs({Z:s.zeta(2),V:s.zeta(3),T:s.zeta(4)}).evalf(30))
def solve():
    M=masters()
    print(M,flush=True)
    pref=inv(gamma(2)*(1+2*b))/2
    U=json.loads((root/'results/v10ibp.json').read_text())
    W=json.loads((root/'results/v9tc.json').read_text())
    out={}
    for key,vals in U.items():
        a=0
        for k,(p,d) in vals.items():
            c=s.sympify(p.replace('^','**'))/s.sympify(d.replace('^','**'))
            a+=expand(b**3*M[k]*c)
        t=expand(pref*a)
        assert not t.has(1/b)
        q=[s.expand((-1)**j*t.coeff(b,j))for j in range(5)]
        diff=[num(v)-u for v,u in zip(q,W[key]['high'])]
        print(key,q,diff,flush=True)
        out[key]=dict(exact=list(map(str,q)),delta=diff)
    assert max(abs(z) for v in out.values() for z in v['delta'])<1e-10
    return dict(masters={k:str(q) for k,q in M.items()},powers=[-4,-3,-2,-1,0],kernels=out)
if __name__=='__main__':
    (root/'results/v10exact.json').write_text(json.dumps(solve(),indent=1)+'\n')
