"""CDR two-resolved-particle cut in gluon fraction y, after the parent-amplitude test."""
from __future__ import annotations
from collections import defaultdict
from functools import lru_cache
from itertools import product
import json
import sympy as s
from v20k3ind_source import ROOT
from v20k3ind_vector import Jet, CF, Q, mono, shuffle, at_one, splitting

N,f = s.symbols('N f')


@lru_cache(None)
def moment(n,w):
    """Integral y^(n-1) G_w(y), with n positive. Subtract y=1 before IBP."""
    assert n>0
    if not w:
        return mono(Q(1,n))
    if w[0]==0:
        out = at_one(w).plus(moment(n,w[1:]),-1)
    else:
        assert w[0]==1
        out = mono(0)
        for j in range(1,n+1):
            out = out.plus(moment(j,w[1:]),-1)
    return mono(Q(1,n)).times(out)


@lru_cache(None)
def weighted(n,w,k):
    # Both logarithms use the GPL convention, including G_1 = log(1-y).
    out = mono(0)
    for v in product((0,1),repeat=k):
        for u,m in shuffle(w,v).items():
            out = out.plus(mono(m).times(moment(n,u)))
    return mono((-4)**k).times(out)


def components(h,conjugate=False):
    a = splitting(0,1,h)
    b = splitting(1,1,h).times(mono(s=1))
    if conjugate:
        a,b = [Jet({k:(-v if k[3] else v) for k,v in t.items()}) for t in (a,b)]
    return a,b,a.plus(b,-1)


def integrand(label,h):
    # u=(S_+, x S_-). The d-dimensional trace is
    # u.v^* - e (u_1-u_2)(v_1-v_2)^* in x=1-y.
    if label=='two_tree':
        a = splitting(0,2,h)
        b = splitting(1,2,h)
        evan = splitting(0,2,h-1).plus(mono(s=1).times(splitting(1,2,h-1)),-1)
        trace = a.plus(mono(s=2).times(b)).plus(mono(r=1).times(evan),-1)
        return mono(128,s=1).times(CF).times(trace)
    assert label=='one_one'
    trace = mono(0)
    for n in range(-2,4):
        a,b,c = components(n)
        u,v,_ = components(h-n,True)
        _,_,w = components(h-1-n,True)
        trace = trace.plus(a.times(u)).plus(b.times(v)).plus(c.times(w),-1)
    return mono(64,s=1).times(CF).times(trace)


def integrate(t,k):
    # The factor x in the measurement cancels the last apparent negative
    # quark powers. Integrate in the gluon fraction without partial fractions.
    from math import comb
    out = mono(0)
    for (j,r,x,m,p,a,b,w,l,n,f),c in t.items():
        assert not (l or j) and r>=0 and x>=0
        if m:
            continue
        t0 = mono(c,p=p,a=a,b=b,nc=n,nf=f)
        for u in range(x+1):
            weight = mono((-1)**u*comb(x,u)).times(t0)
            out = out.plus(weight.times(weighted(r+u+1,w,k)))
    return out


def symbolic(t):
    value = 0
    for (j,r,x,m,p,a,b,w,l,d,h),c in t.items():
        assert not (j or r or x or m or w or l)
        value += s.Rational(str(c))*s.pi**p*s.zeta(3)**a*s.zeta(5)**b*N**d*f**h
    return value


def verify():
    # exp(gamma_E e)/Gamma(1-e), independent of the loop order in the pair.
    pref = [s.Integer(1)]
    for j in range(1,6):
        pref.append(s.expand(-sum(s.zeta(k)*pref[j-k] for k in range(2,j+1))/s.Integer(j)))
    ref = json.loads((ROOT/'results/v20end_pair.json').read_text(encoding='utf8'))['coefficients']
    answer = {}
    for label in ('two_tree','one_one'):
        cut = {p:integrand(label,p) for p in range(-4,2)}
        raw = {}
        errors = []
        for h in range(-4,2):
            raw[h] = sum(symbolic(integrate(cut[i],h-i)) for i in range(-4,h+1))
            value = sum(pref[h-i]*raw[i] for i in range(-4,h+1))
            expected = s.sympify(ref[label][str(h)],locals={'CA':N,'CF':(N-1/N)/2,'F':f/2})
            diff = s.expand(value-expected)
            assert not diff, (label,h,diff)
            errors.append(str(diff))
        answer[label] = dict(epsilon_powers=list(range(-4,2)),differences=errors)
        print(label,errors,flush=True)
    return answer
