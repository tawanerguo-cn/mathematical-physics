"""Check the r and v moment tables, old face and cubic result independently."""
import json
from pathlib import Path
import mpmath as mp
import sympy as s
from v20edgeB import value
from v20edgeB2 import (z, X, Y, P, Q, U, R, jtab, values, kernel, integrate,
                      g_moments, end, Z4, d2_kernel, raw_integral)


def check_moments():
    mp.mp.dps=52
    t=mp.mpf('0.4')
    repl={z:t,X:mp.log(t),Y:mp.log(1-t),P:mp.polylog(2,1-t),
          Q:mp.polylog(3,1-t),U:mp.polylog(3,t)}
    def val(f):
        return mp.mpf(str(s.N(f.subs(repl),47)))
    def check(x,y):
        assert abs(x-y)<mp.mpf('1e-43'),(x,y)
    for kind,h in [('plain',lambda r:1),('logr',mp.log),('log1r',mp.log1p)]:
        for k in range(4 if kind=='plain' else 3):
            direct=mp.quad(lambda r:(1+r*t)*mp.log1p(r*t)**k*h(r)/(1+r)**4,[0,1,mp.inf])
            check(val(R(k,kind)),direct)
    def f(v,k):
        d,l=mp.log(v),mp.log(1-v)
        h=(1-v)/v
        a=-1-h*l
        b=2+h*(2*l-l*l)
        c=-6+h*(-6*l+3*l*l-l**3)
        return (1,a-2*d,b/2-2*d*a,-c/6+d*b-2*d**2*a)[k]
    for kind,h in [('plain',lambda v:1),('logg',lambda v:mp.log(t/v)),
                   ('log1g',lambda v:mp.log(1-t/v))]:
        for k,g in enumerate(jtab(kind)):
            direct=mp.quad(lambda v:t*(v-t)/v**4*f(v,k)*h(v),[t,1])
            check(val(g),direct)
    for u in (mp.mpf('0.125'),mp.mpf('5')):
        for k,y in enumerate(g_moments(mp.log(u))):
            def row(g):
                d=mp.log(g)+mp.log(1-g)
                l=mp.log(g+u)
                return g**4*(1-g)/(u+g)**4*(1,mp.log(u)+6*d-3*l,l-d)[k]
            check(y,mp.quad(row,[0,1]))


def test():
    check_moments()
    assert end((1,0,0,0))==-Z4
    assert integrate(kernel('plain'))==value()
    # Check the D² term independently of the integrated moments.
    a,b,d=s.symbols('a b d')
    L=a+b
    direct=-L**3/6+d*L**2-2*d**2*L
    assert s.expand(direct).coeff(a,1)==-b**2/2+2*b*d-2*d**2
    assert s.expand(integrate(d2_kernel())-16*s.zeta(3)/9+s.Rational(289,1944)+s.pi**4/45)==0
    assert abs(raw_integral(.12)-float(values()['cubic']))<1e-12
    report=json.loads((Path(__file__).resolve().parents[1]/'results'/'v20edgeB2.json').read_text(encoding='utf-8'))
    for k,x in values().items():
        assert s.expand(s.sympify(report['values'][k])-x)==0
        assert mp.mpf(report['checks'][-1]['absdiff'][k])<mp.mpf('1e-36')
    print('10 r, 10 v and 6 g moments, B, corrected D²A term, unexpanded 4D integral and 3 faces verified')


if __name__=='__main__':
    test()
