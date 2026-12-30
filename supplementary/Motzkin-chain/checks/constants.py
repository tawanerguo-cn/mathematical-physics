"""Check the closed prefactors against finite half-path sums and the floor convention."""
from __future__ import annotations

import csv
import math
import pathlib
import sys

DEFAULT = [(1,1.2), (1,1.5), (1,2), (2,1.2), (2,1.5), (2,2), (3,2), (5,1.5)]
OUTPUT = pathlib.Path(__file__).with_name("coefficients.csv")


def mul(f, u, z):
    """Multiply f(x) by 1+z*u*x+u**2*x**2."""
    g = [0.0] * (len(f) + 2)
    for j, c in enumerate(f):
        g[j] += c
        g[j+1] += z*u*c
        g[j+2] += u*u*c
    return g


def products(s, q, depth):
    z = s**-0.5
    u, v = [1.0], [1.0]
    for h in range(depth):
        u = mul(u, q**(h+.5), z)
        v = mul(v, q**(h+1), z)
    w = mul(v, 1.0, z)
    even = [a*a for a in u]
    odd = [q**.25 * a*w[r+1] for r,a in enumerate(v)]
    return even, odd


def half_paths(s, q, n):
    """Finite weighted left/right half-path sums in height order.

    Propagate from either endpoint towards the middle.  Relative to the maximal
    slope, a flat costs one missing height unit and a down step costs two.
    Both sides use the actual distance of a step from the centre.
    """
    def half(length):
        v = [1.0]
        for step in range(1, length+1):
            x = q**((n+1)/2-step)
            w = [0.0] * (step+1)
            for h, a in enumerate(v):
                w[h+1] += a
                w[h] += a * s**-.5 * x
                if h:
                    w[h-1] += a*x*x
            v = w
        return v
    a = half(n//2)
    b = half(n-n//2)
    return [x*y*q**((n%2)/4) for x,y in zip(a, b)][::-1]


def entropy_offset(weights, s):
    z = math.fsum(weights)
    return -math.fsum(w/z*(math.log(w/z) + r*math.log(s))
                      for r,w in enumerate(weights) if w/z > 0)


def constants(s, t, depth=120):
    q = t**-2
    weights = products(s, q, depth)
    p = list(map(math.fsum, weights))
    assert p[0] > p[1] > 0
    offsets = []
    for parity in range(2):
        finite = half_paths(s, q, 2*depth+parity)
        discrepancy = math.fsum(abs(x-y) for x,y in zip(finite,weights[parity]))
        discrepancy += math.fsum(weights[parity][len(finite):])
        assert discrepancy < 2e-12*p[parity]
        offsets.append(entropy_offset(weights[parity], s))
        assert abs(entropy_offset(finite,s)-offsets[-1]) < 1e-11

    # In the independent calculation P_odd omits the quarter-power adjustment.
    p_floor = [p[0], p[1]*q**(-.25)]
    a = lambda l: (l*l)//4
    rows = []
    for n in range(4,8):
        nu = n%4
        main = math.fsum(q**((j-n/2)**2/2)/(p[(n-2-j)%2]*p[j%2])
                         for j in range(-depth, depth+1))
        common = (1-q)/(2*(1+q)*math.sqrt(s))
        K = common/(p[(n-1)%2]*main)
        alt = math.fsum(q**(a(j)+a(nu-j)-a(nu-1))/
                        (p_floor[j%2]*p_floor[(nu-j)%2])
                        for j in range(-depth, depth+1))
        C = common/(p_floor[(n-1)%2]*alt)
        b = n*n/8 + n/2 + .25
        assert math.isclose(K*q**b,C*q**((n+2)**2//8),rel_tol=2e-13)
        rows.append(dict(s=s, t=t, N_mod_4=nu, P0=p[0], P1=p[1], K=K,
                         scaled_by_t_to_N2_over_4_plus_N=K/math.sqrt(t),
                         gs_entropy_offset_nats=offsets[n%2]))
    assert rows[0]['K'] > rows[2]['K']
    assert math.isclose(rows[1]['K'],rows[3]['K'],rel_tol=5e-14)
    return rows

def main():
    rows = []
    for s,t in DEFAULT:
        sample = constants(s,t)
        deep = constants(s,t,180)
        for row,check in zip(sample,deep):
            for key in row:
                assert math.isclose(row[key],check[key],rel_tol=2e-12,abs_tol=1e-14)
            rows.append(row)
    if sys.argv[1:] == ["--write"]:
        with OUTPUT.open("w",encoding="utf-8",newline="") as target:
            w = csv.DictWriter(target, fieldnames=list(rows[0]), lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
    elif not sys.argv[1:]:
        with OUTPUT.open("r",encoding="utf-8",newline="") as source:
            saved = list(csv.DictReader(source))
        assert len(saved)==len(rows)
        for row,other in zip(rows,saved):
            for key,val in row.items():
                assert math.isclose(val,float(other[key]),rel_tol=2e-12,abs_tol=1e-14)
    else:
        raise SystemExit("usage: python constants.py [--write]")
    print(f"OK: {len(rows)} coefficient checks")


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Do not disable assertions")
    main()
