"""最后 126 项所需的裸标量 B。两种积分顺序与公式见 derivations/v20edgeB.md。"""
from functools import lru_cache
import json
from pathlib import Path

import mpmath as mp
import sympy as s

z, X, Y, P = s.symbols("z X Y P")
Z2, Z3 = s.zeta(2), s.zeta(3)


@lru_cache(None)
def primitive(n, p=0, q=0):
    """∫_z^1 v^(-n) log(v)^p log(1-v)^q dv，X,Y,P 是 z 端的函数。"""
    if n == 1:
        return {(0, 0): -X, (1, 0): -X**2 / 2, (0, 1): -P - X*Y}[p, q]
    h = (z**(1-n) - 1) * X**p * Y**q
    if p:
        h += p * (primitive(n, p-1, q) - primitive(1, p-1, q))
    if q:
        h -= q * sum(primitive(j, p, q-1) for j in range(1, n))
    return s.expand(h / (n-1))


def v_integrals(n):
    """v^(-n) 乘以 1、M1−2D、M2/2−2D M1 后的三个原函数。"""
    def d(p, q):
        return primitive(n+1, p, q) - primitive(n, p, q)
    a = primitive(n)
    b = d(0, 1) + 2*primitive(n, 1)
    return s.Matrix([a, -a - b, a + b - d(0, 2)/2 + 2*d(1, 1)])


def kernel():
    """w、r、v 积分后的 z 被积函数。"""
    j = z*(v_integrals(3) - z*v_integrals(4))
    a = 1-z
    r0 = (2+z)/6
    r1 = z**3/(6*a**2) * (a/z**2 + X)
    r2 = z**3/(3*a**2) * (a/z - P)
    return s.cancel(s.Rational(9, 2)*r2*j[0] + 3*r1*j[1] + r0*j[2])


def moments(k):
    """∫_0^1 z^(k−1) (1,X,Y,X²,Y²,XY,P) dz。"""
    k = s.Integer(k)
    h, h2 = s.harmonic(k), s.harmonic(k, 2)
    return {s.S.One: 1/k, X: -1/k**2, Y: -h/k,
            X**2: 2/k**3, Y**2: (h**2+h2)/k,
            X*Y: h/k**2 + (h2-Z2)/k, P: (Z2-h2)/k}


# 每组均绝对可积。Y+z 必须保持完整，不给拆开的发散项单独赋值。
ENDPOINTS = (
    (X**2/(1-z), 2*Z3),
    (X**2/(1-z)**2, 2*Z2),
    (X/(1-z), -Z2),
    (X*Y/z, Z3),
    (Y**2/z, 2*Z3),
    (Y**2/z**2, 2*Z2),
    (Y/z, -Z2),
    (X*(Y+z)/z**2, Z2-1),
    ((Y+z)/z**2, -s.S.One),
)


@lru_cache(None)
def pieces():
    """抽取端点项并逐项核对余式。返回多项式部分和端点部分。"""
    f = kernel()
    poly = s.S.Zero
    for (i, j, k), coeff in s.Poly(f, X, Y, P).terms():
        num, den = s.fraction(s.cancel(coeff))
        poly += s.div(num, den, z)[0] * X**i * Y**j * P**k
    e = s.cancel(f - poly)
    # 公分母后求唯一定系数，不引入端点截断或独立有限部。
    u = s.symbols("c0:9")
    residual = s.together(e - sum(c*a for c, (a, _) in zip(u, ENDPOINTS)))
    constraints = s.Poly(s.fraction(residual)[0], z, X, Y, P).coeffs()
    (sol,) = s.linsolve(constraints, *u)
    assert all(c.is_Rational for c in sol)
    endpoint = sum(c*v for c, (_, v) in zip(sol, ENDPOINTS))
    regular = sum(c*moments(n+1)[X**i * Y**j * P**k]
                  for (n, i, j, k), c in s.Poly(poly, z, X, Y, P).terms())
    return s.expand(regular), s.expand(endpoint)


def value():
    """原归一化的标量边界 B，未乘外部常数。"""
    return sum(pieces())


def quadrature(step="0.04", xmax="4.8", dps=85):
    """独立的 a=r t 双指数求积。对 t 做 Euler 积分，保留 a 与 v。"""
    with mp.workdps(dps):
        h = mp.mpf(step)
        n = int(mp.nint(mp.mpf(xmax) / h))
        aa, vv = [], []
        for j in range(-n, n+1):
            x = j*h
            y = mp.pi*mp.sinh(x)
            jac = h*mp.pi*mp.cosh(x)
            a = mp.exp(y)
            g = mp.hyp2f1(4, 2, 7, 1/(1+a)) / (30*(1+a)**4)
            aa.append((a, jac*a*g))
            v, q = a/(1+a), 1/(1+a)
            ell, d = -mp.log1p(a), -mp.log1p(1/a)
            m1 = -1 - q/v*ell
            m2 = 2 + q/v*(2*ell-ell**2)
            vv.append((v, jac*q, 3*(m1 - 2*d), m2/2 - 2*d*m1))

        def row(a):
            total = mp.mpf(0)
            for v, weight, c, d in vv:
                av = a*v
                log = mp.log1p(av)
                total += weight*(1+av)*((9*log/2+c)*log+d)
            return total
        return mp.fsum(weight*row(a) for a, weight in aa)


def run():
    reg, end = pieces()
    b = value()
    assert b == -s.Rational(3593, 10368) - s.pi**2/192 + 3*Z3/8
    report = dict(regular=str(reg), endpoint=str(end), B=str(b),
                  decimal=str(b.evalf(75)), quadrature=[])
    with mp.workdps(85):
        exact = mp.mpf(str(b.evalf(85)))
        for step in ("0.03", "0.02"):
            v = quadrature(step)
            err = abs(v - exact)
            report["quadrature"].append(dict(step=step, xmax="4.8", dps=85,
                                              value=mp.nstr(v, 75), absdiff=mp.nstr(err, 8)))
            print(report["quadrature"][-1], flush=True)
            assert err < mp.mpf("1e-34")
    out = Path(__file__).resolve().parents[1] / "results" / "v20edgeB.json"
    out.write_text(json.dumps(report, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    run()
