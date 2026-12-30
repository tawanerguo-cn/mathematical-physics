"""Audit of C_F(T_F n_f)^2 poles on the open angular interval.

Use python data/nlo_poles.py from the project root. See derivations/nlo_audit.md.
Dimensionally regulated production and decay need not be known beyond the
four-dimensional limit, because all poles vanish before that limit is taken.
"""
from pathlib import Path
from sympy import Rational as Q, symbols, expand, factor, pi
import json

e, L, ell, r2 = symbols("eps L log_u r2")
h0, h1, h2, d0, d1 = symbols("h0 h1 h2 d0 d1")
H = h0 + h1*e + h2*e**2
D = d0 + d1*e
b, c = Q(2,3), Q(5,3)
# Reflection identity for Gamma(1+eps)Gamma(1-eps) first.
# Divide by exp(gamma_E eps) Gamma(1-eps) / Gamma(2-2 eps)
# on both sides of the optical theorem identity.
volume = (2-2*e)/(3-2*e)
disc = 6*b*(1-e)**2/((3-2*e)*(2-2*e))
assert factor(volume - disc) == 0
# Linear coefficient of log R from 6 B(2-eps,2-eps).
assert -2 + 2*(1 + Q(1,2) + Q(1,3)) == c
R = 1 + (c+L)*e + r2*e**2
sinc = lambda n: 1 - pi**2*n*n*e**2/6
power = lambda n: 1 - n*e*ell + n*n*e*e*ell**2/2
# Delta pieces are after integrating the constant test function over [0,1].
# Regular pieces multiply du/u. 'D' is the *difference* of test functions.
parts = {
    "Bf_delta": {
        "coupling_CT": b*H/e,
        "one_cut": -b*R*sinc(1)*H/e,
    },
    "Bf_regular": {"one_cut": b*R*sinc(1)*power(1)*D},
    "Cff_delta": {
        "VV_2x0": Q(3,4)*b**2*H/e**2,
        "VV_1x1": Q(1,4)*b**2*H/e**2,
        "RV_CT": -2*b**2*R*sinc(1)*H/e**2,
        "RV_cut_with_bubble": b**2*R**2*sinc(2)*H/e**2,
    },
    "Cff_regular": {
        "RV_CT": 2*b**2*R*sinc(1)*power(1)*D/e,
        "RV_cut_with_bubble": -2*b**2*R**2*sinc(2)*power(2)*D/e,
    },
}
expected = {
    "Bf_delta": -b*(c+L)*h0,
    "Bf_regular": b*d0,
    "Cff_delta": b**2*((c+L)**2-pi**2/3)*h0,
    "Cff_regular": 2*b**2*(ell-c-L)*d0,
}
def coefficients(poly):
    p = expand(poly)
    return {str(i): str(factor(p.coeff(e, i))) for i in range(-4,1)}
def audit():
    report = {}
    for kind, column in parts.items():
        total = expand(sum(column.values()))
        assert all(total.coeff(e, i) == 0 for i in range(-4,0))
        assert expand(total.coeff(e,0) - expected[kind]) == 0
        report[kind] = {k: coefficients(v) for k,v in column.items()}
        report[kind]["sum"] = coefficients(total)
    # RG shift through order a^3, with the n_f part of beta_0/2 equal to -b.
    for name, born in (("delta",h0),("regular",0)):
        Bf, Cff = expected["Bf_"+name], expected["Cff_"+name]
        assert expand(Cff-Cff.subs(L,0)+2*b*L*Bf.subs(L,0)-b*b*L*L*born) == 0
    return report


def check_d_production(d):
    """Explicit even-dimensional Clifford representation, normalized tr(1)=4."""
    import numpy as np
    from functools import reduce
    eta = np.array([1]+[-1]*(d-1))
    p = [np.array(m) for m in ([[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]])]
    g = np.array([reduce(np.kron,[p[2]]*(i//2)+[p[i%2]]+[np.eye(2)]*((d-i-1)//2))
                  for i in range(d)])
    g[1:]*=1j
    n = g.shape[-1]
    anti = g[:,None]@g[None,:]+g[None,:]@g[:,None]
    assert np.all(anti == 2*np.diag(eta)[:,:,None,None]*np.eye(n))
    def contract(v):
        return np.einsum("a,aij->ij",v*eta,g)
    def block(v):
        return g[:,None]@contract(v)@g[None,:]
    rows = []
    for A,B,u in ((.20,.40,.02),(.71,.41,.22),(.85,.20,.10),(.40,.11,.0)):
        S = 1-A-B+u
        c = 1-2*S/((1-A)*(1-B))
        q,p1,p2 = np.zeros((3,d))
        q[0]=1
        p1[:3]=np.array([1,1,0])*(1-A)/2
        p2[:3]=np.array([1,c,np.sqrt(1-c*c)])*(1-B)/2
        k=q-p1-p2
        assert abs(k@(k*eta)-u)<1e-13
        T=block(q-p2)/B-block(q-p1).swapaxes(0,1)/A
        bar=g[0]@T.conj().swapaxes(-1,-2)@g[0]
        P=contract(p1)@T@contract(p2)
        trace=np.einsum('amij,amji,a,m->',P,bar,eta,eta).real/(n*(d-2))
        err_g=np.linalg.norm(np.einsum('amij,a->mij',P,eta*k))
        err_q=np.linalg.norm(np.einsum('amij,m->aij',P,eta*q))
        D=(4-d)/2
        exact=(1-D)*(A*B-u)*(1/A**2+1/B**2)+2*((1+u)*S-D*(A*B-u))/(A*B)
        err=abs(trace/exact-1)
        assert max(err,err_g,err_q)<1e-12
        rows.append(dict(d=d,A=A,B=B,u=u,trace=float(trace),expected=exact,
                         relative=float(err),ward_gluon=float(err_g),ward_current=float(err_q)))
    return rows

if __name__ == "__main__":
    report = audit()
    for k,v in report.items():
        print(k,v["sum"])
    report["production"] = sum([check_d_production(d) for d in (4,6,8)],[])
    for name in ["relative","ward_gluon","ward_current"]:
        print("maximum",name,max(row[name] for row in report["production"]))
    out = Path(__file__).resolve().parents[1]/"results"/"nlo_poles.json"
    out.write_text(json.dumps(report,indent=2)+"\n", encoding="utf-8")
