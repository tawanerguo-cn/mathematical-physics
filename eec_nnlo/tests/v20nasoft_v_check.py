"""Independent timelike-to-null soft limit, direct spin circles and PS poles."""
from itertools import combinations
from math import log
import json

import mpmath as mp
import numpy as np
from scipy.integrate import quad_vec

from v20nasoft_check import tree, scaled, poles
import v20nasoft_v as V
import v20nasoft as S


def massive(edges, eta):
    # v=p2+eta*Q, Q^2=1, so v^2=eta*(x2+eta) and 2v.p2=eta*x2.
    h = list(map(mp.mpf,edges))
    pairs = list(combinations(range(4),2))
    x = [sum(t for t,ij in zip(h,pairs) if k in ij) for k in range(4)]
    A = [a+eta*b for a,b in zip((h[0],0,h[3],h[4]),x)]
    v2 = eta*(x[1]+eta)
    def term(i,j,t):
        c = -1 if (i,j) in ((0,1),(2,3)) else mp.mpf('.5')
        return c*(mp.log(t)*mp.log(A[i]*A[j])+.5*mp.log(A[i]/A[j])**2
                  -mp.polylog(2,1-v2*t/(A[i]*A[j])))
    return mp.fsum(term(i,j,t) for t,(i,j) in zip(h,pairs))


def ring(z,q,h,t):
    # Original unprojected v4b traces on a uniform mixed-measurement circle.
    w,v = q*h/(1-z),(1-q)*h/z
    g = w*v
    D = 1-t*(w+z*(1-w)*(1-v))
    W,u = (1-t)*(1-g*t),g*t*t
    x = W/D
    a,b = t*(1+g)-(1-x),1-x
    A,B = a-u,b-u
    L = z*x*(a+b)-A
    N2 = L*L+4*x*x*u*z*(1-z)
    K0 = 2*z*x*(1-z)*(a+b)+(2*z-1)*L
    J = 4*z*(1-z)*W*(a*b-u)
    phi = np.pi*(np.arange(8192)+.5)/8192
    y = u*x*(K0+np.sqrt(J)*np.cos(phi))/N2
    i = z*x*y
    k = y-u-i
    edges = W,i,A-i,k,B-k,u
    ref = np.mean(V.gluon(edges)*y**2*u*tree(edges),axis=1)
    ref *= 2*(1-g)*W**2/(q*(1-q)*D**3)
    calc = S.value(V.project(z,q,h,t),log(u))
    event = tuple(np.broadcast_to(p,phi.shape)[3023] for p in edges)
    return scaled(calc,ref),event


def massless(z):
    def integrand(v):
        x = (1-v)*(1+v)
        d = 1-z*x
        y = v*v/d
        A,B,W = z*x*y,v*v,(1-z)*x/d
        a,b,s = log(A),log(B),log(W)
        weight = 2*v*(x*y)**2*(x*x+(2-x-y)**2)/(A*B*d)
        return weight*np.array([0.,4*b/3-13/9,
               2/3*(-s*s+2*b*b+s*(a-b)+a*b)-13/18*(a+5*b)+83/18-2*S.Z2/3])
    return np.stack([poles(z,"PS")[0],
                     quad_vec(integrand,0.,1.,epsabs=2e-11,epsrel=1e-12)[0]])


def run():
    out = dict(ring=[],null_limit=[],ps_poles_0_5=massless(.5).tolist())
    for p in [(.13,.36,.14,.62),(.5,.29,.43,.58),(.88,.21,.33,.47)]:
        err,event = ring(*p)
        out["ring"].append(err)
        with mp.workdps(65):
            raw = massive(event,mp.mpf("1e-34"))
            refined = massive(event,mp.mpf("1e-45"))
            out["null_limit"].append(dict(
                absolute_change=float(abs(raw-refined)),
                scaled=scaled(V.gluon(event)[1],float(refined))))
    def last(name,key):
        return np.asarray(json.loads((S.ROOT/name).read_text(encoding="utf-8"))["samples"][-1][key])
    ps = last("results/v20nasoft_v.json","PS")
    other = json.loads((S.ROOT/"results/v20nasoft.json").read_text(encoding="utf-8"))
    prev = np.array(other["samples"][-1]["values"]["PS"])
    out["same_gluon_pole_absolute"] = float(np.max(np.abs(ps[0]-prev[0])))
    out["massless_scaled"] = scaled(ps[:,:3],massless(.5))
    print(json.dumps(out,indent=2))
    assert max(out["ring"])<2e-8
    assert max(t["scaled"] for t in out["null_limit"])<1e-12
    assert out["same_gluon_pole_absolute"]<1e-9 and out["massless_scaled"]<1e-9
    (S.ROOT/"results/v20nasoft_v_check.json").write_text(json.dumps(out,indent=2)+"\n",encoding="utf-8")


if __name__=="__main__":
    run()
