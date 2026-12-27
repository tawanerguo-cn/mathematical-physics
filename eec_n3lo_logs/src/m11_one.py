"""Independent finite checks of section 122. Only the eight-body fibre is read."""
import argparse
from collections import Counter
from fractions import Fraction as F
from itertools import product
from pathlib import Path

import mpmath as mp

from common import RESULTS, read_result, save_result
from hard_power import AXES, C, R, denom
from single_shapes import unpack
from tree_routes import templates

NAME = "m11_one.json"
CLUSTER = {3: "sh", 66: "sj", 129: "kh", 192: "kj", 130: "sk",
           131: "skh", 194: "skj"}
KINDS = {
    "A": ["kh|sk+skj", "kj|sk+skh"],
    "B_hj": ["sh|sk+skj", "kj+sh|sk"],
    "B_jh": ["sj|sk+skh", "kh+sj|sk"],
    "B_jj": ["kj+skj|sk", "sj|sk+skj", "sj+skj|sk"],
    "C": ["sk|sk+skj"],
}


def catalogue(base):
    x = read_result("single_shapes.json.gz", base)["by_id"]["40"]
    expected = {k for keys in KINDS.values() for k in keys}
    def word(side):
        return "+".join(sorted(CLUSTER[i] for i in side if i in CLUSTER))
    counts = Counter("|".join(sorted((word(a), word(b))))
                     for fibre in x["fibres"] for a, b, c in unpack(fibre, x["shares"]))
    assert sum(counts.values()) == x["pairs"] == 288090
    assert {k for k, v in counts.items() if v == 6750} >= expected, counts
    return {t: {k: counts[k] for k in keys} for t, keys in KINDS.items()}


def hard():
    dist = {''.join(map(str, ax)): Counter() for ax in AXES}
    critical = Counter()
    for kind, place, ns, left, right in templates():
        if kind not in ("W-A", "W-N"):
            continue
        for x, j, d in AXES:
            v, m = max(x, j), min(x, j)
            phi = {"h": x, "j": j, "N": m}[place]
            cost = sum(denom(mask, x, j, d) for mask in (*left, *right))
            nn = sum(C in side for side in (left, right))
            ab = sum(R in side for side in (left, right))
            for tag, hits in (("A", [x, j]), ("B_hj", [x, j]),
                              ("B_jh", [j, x]), ("B_jj", [j, j]), ("C", [j])):
                near = 3 - len(hits)
                scalar = (2 * j + 3 * x + d + 5 * (v+d)
                          - (2 * near + len(hits) + 2) * (v+d)
                          - sum(hits) - v - phi - cost)
                num = near * (v+d) + sum(hits) + 2*v + phi + nn*m
                raw = scalar + num
                assert raw == 2*j + 3*x + d + v + nn*m - cost
                if not v:
                    assert raw == 1 - ab
                    final = raw + ((4 + ab) - (6 - ab) + 2)//2
                elif raw == 0:
                    assert (x, j, d, cost) == (0, 1, 1, 4)
                    assert R in (left if ns == "L" else right)
                    if nn == 1:
                        # Two additional aligned vertices in the second tree.
                        assert ab in (1, 2)
                    else:
                        assert ab == nn == 2 and 4+ab > 6-ab
                    critical[nn] += 1
                    final = 1
                else:
                    final = raw
                assert final > 0
                dist[f"{x}{j}{d}"][str(final)] += 1
    return {"minima": {k: min(map(int, v)) for k, v in dist.items()},
            "tests": sum(sum(v.values()) for v in dist.values()),
            "critical_hj": {str(k): v for k, v in critical.items()}}


def middle():
    """Check exact divided differences of the three moving shells."""
    n = 0
    for c1, c2, f, g in product((F(5, 4), F(7, 9)), (F(6, 5), F(3, 4)),
                                 (F(2), F(3)), (F(5), F(7))):
        a = (1, c1, c2)
        x = (0, -f/c1, -g/c2)
        for r in range(8):
            lhs = sum(x[i]**r/(a[i]*mp_prod([a[l]*(x[i]-x[l]) for l in range(3)
                                           if i != l])) for i in range(3))
            rhs = sum(x[1]**s*x[2]**(r-2-s) for s in range(r-1))/(c1*c2)
            assert lhs == rhs
            n += 1
    return n


def mp_prod(xs):
    p = 1
    for x in xs:
        p *= x
    return p


def endpoint_counts():
    n = 0
    for t, i, l in product(range(9), repeat=3):
        # A, frequency integral.
        assert int(i+t == 0) + int(i >= 1) <= 1
        # B(q), v integral and frequency in the combined Gamma quotient.
        assert int(l == 0) + int(i >= 0) <= 2
        for m in (0, 1):
            # B_jj(k) or C, using maximal numerator degree 2l.
            at_zero = 1 + t + i + 1 - (1 + t)
            at_infty = (2-m-l) + (m+t+l) - (1+t)
            assert min(at_zero, at_infty) >= 1
            if m+t+l == 0:
                assert m == t == l == 0
        n += 1
    mx = Counter()
    for N, l in product(range(-15, 16), range(10)):
        # Equation (122.9), integer part c of the power at e.
        for mode, c in (("h-j", -1), ("j-h", -1), ("same", -2)):
            pole = int(1+N+l <= 0) + int(1+c <= 0) + int(-1-N-c <= 0)
            pole -= int(N >= 0) + int(2+N+c+l <= 0)
            assert pole <= 1
            mx[mode] = max(mx[mode], pole)
            n += 1
    return {"cases": n, "maximum_outer": dict(mx)}


def phases():
    """Integrate the two lips separately in an actual convergence strip."""
    mp.mp.dps = 50
    z = mp.mpf("0.38")
    p = mp.mpf("0.65")
    H = mp.gamma(z)*mp.gamma(p-z)/mp.gamma(p)
    # integral of y^(z-1)/(y-1 +/- i0)^p on the two intervals.
    part1 = mp.quad(lambda t: t**(z-1)*(1-t)**(-p), [0, 1])
    part2 = mp.quad(lambda t: t**(p-z-1)*(1-t)**(-p), [0, 1])
    for sgn in (-1, 1):
        direct = (mp.exp(-mp.j*mp.pi*sgn*p)*part1 + part2)/H
        assert abs(direct-mp.exp(mp.j*mp.pi*sgn*(z-p))) < mp.mpf("1e-13")
    # Exact exponents modulo 2. Values on three rational directions.
    n = 0
    for b, zeta in ((F(1, 17), F(1, 29)), (F(2, 19), -F(1, 23)), (F(1, 31), 0)):
        for t, i, l in product(range(6), repeat=3):
            far = 1 + (-1 + 4*b + zeta + t+i+l)
            local_A = 2*b+i-1+t+l
            local_B = 2*b+zeta+i+t-1+l
            assert (far+local_A-(1+6*b+zeta)) % 2 == 0
            assert (far+local_B-(1+6*b+2*zeta)) % 2 == 0
            for m in (0, 1):
                assert (1+m-2+4*b+zeta+t+i+l+m+t+i+l-(1+4*b+zeta)) % 2 == 0
            n += 1
    return {"phase_triples": n, "lip_integrals": 2, "tolerance": "1e-13"}


def highest_B():
    """Read the simultaneous leading term from the uncombined Beta and angle."""
    mp.mp.dps = 70
    b = mp.mpf("1e-20")
    n = 0
    for slope, i in product((0, 1, -1, -2), range(9)):
        l2, l3, l4 = ((r+slope)*b for r in (2, 3, 4))
        # Avoid the removable 0/0 of B(1+Z,-Z)/Gamma(-Z) at slope -2.
        if slope == -2:
            l2 += b*b
            l3 += b*b
            l4 += b*b
        Z = i+l2
        vq = (mp.gamma(b)*mp.gamma(1+b+Z)*mp.gamma(-b-Z)
              / (mp.gamma(-Z)*mp.gamma(1+2*b+Z)))
        raw = mp.beta(1+Z, -Z)*vq
        positive = -mp.exp(-mp.j*mp.pi*Z)*raw
        negative = (-1)**i*raw
        vk = mp.gamma(b)**2*mp.gamma(1-b)/mp.gamma(2*b)
        real = mp.beta(1+l2+i, 2*b)*vk
        cq = -mp.expm1(mp.j*mp.pi*2*l3)/(-mp.j*mp.pi)
        ck = -mp.expm1(mp.j*mp.pi*l4)/(-mp.j*mp.pi)
        assert abs(b*cq*positive-2) < mp.mpf("1e-16")
        assert abs(b*(cq*negative+ck*real)-(2+slope)) < mp.mpf("1e-16")
        n += 1
    return {"orders_directions": n, "b": "1e-20", "tolerance": "1e-16"}


def evaluate(base):
    result = {"catalogue": catalogue(base), "hard": hard(), "moving_shells": middle(),
              "angular": endpoint_counts(), "phases": phases(), "highest_B": highest_B()}
    assert sum(sum(row.values()) for row in result["catalogue"].values()) == 67500
    return result


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", type=Path, default=RESULTS)
    ap.add_argument("--out", type=Path)
    ap.add_argument("--check", action="store_true")
    args = ap.parse_args()
    data = evaluate(args.base)
    if args.check:
        assert data == read_result(NAME, args.base)
    if args.out:
        save_result(NAME, data, args.out)
    print(data)
