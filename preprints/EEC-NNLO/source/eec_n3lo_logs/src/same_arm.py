"""Section 50f. Independent split of the unrotated sign cells at fixed arm ratios.
Uses half-axis Beta integrals, without a frequency transform, for the radial part.
"""

import argparse
from pathlib import Path
from fractions import Fraction as F
import mpmath as mp
from common import RESULTS, save_result


def integral(l, r, t1, t2, alpha, L, p, q, b, inverse=0):
    # Integrate the five affine pieces, using 1/|X| on each unbounded one.
    if inverse:
        endpoints = [
            (l, r, b - 1),
            (inverse - l, inverse - r, -L),
            (l + inverse * t1, r + inverse * t1, p),
            (l + inverse * t2, r + inverse * t2, q),
        ]
    else:
        endpoints = [
            (l, r, alpha - 1),
            (1 - l, 1 - r, -L),
            (1 + t1 * l, 1 + t1 * r, p),
            (1 + t2 * l, 1 + t2 * r, q),
        ]

    def power_pair(v):
        if abs(v) < mp.eps * 64:
            return 0
        return abs(v)

    support = [(power_pair(left), power_pair(right), e) for left, right, e in endpoints]

    def f(t):
        if t == 0 or t == 1:
            return mp.mpf(0)
        u, v = t**12, (1 - t) ** 12
        d = u + v
        jac = 12 * (t * (1 - t)) ** 11 / (d * d)
        return jac * mp.fprod(((v * l0 + u * r0) / d) ** s for l0, r0, s in support)

    return (r - l) * mp.quad(f, [0, mp.mpf(".5"), 1])


def test(entry):
    a, h, b, p, q, t1, t2 = [mp.mpf(v) for v in entry]
    L = a + b + p + q
    gamma = 1 - L - h
    assert 0 < L < 1 and h > 0 and gamma > 0 and a > 0 and b > 0 and 0 < t1 < t2
    cuts = [(0, t1, -1), (-1 / t1, -1 / t2, 0), (-1 / t2, 0, 0), (0, 1, 0), (0, 1, 1)]
    vals = [integral(lo, hi, t1, t2, a, L, p, q, b, branch) for lo, hi, branch in cuts]
    pattern = [(-1, 1, -1, -1), (-1, 1, 1, -1), (-1, 1, 1, 1), (1, 1, 1, 1), (1, -1, 1, 1)]
    i = mp.j
    pi = mp.pi
    err = []
    minabs = []
    for sigma in (1, -1):
        for m1, m2 in [(0, 0), (0, 1), (1, 0), (1, 1), (3, 2)]:
            m = m1 + m2
            l1, l2 = p - m1, q - m2
            terms = {}
            for X, (sx, st, s1, s2) in zip(vals, pattern):
                for sign in (1, -1):
                    g = sign * st
                    if g == sigma:
                        parts = [(-g, mp.beta(L, h)), (g, mp.beta(gamma, h))]
                    else:
                        parts = [(g, mp.beta(L, gamma))]
                    for sy, radial in parts:
                        code = (sign, sx * sign, sy, s1 * sign, s2 * sign)
                        phase = mp.exp(i * pi / 2 * ((1 - a) * code[1] + (1 - h) * sy + (1 - b) * sign))
                        coeff = -phase * (-s1 * sign) ** m1 * (-s2 * sign) ** m2
                        terms[code] = terms.get(code, 0) + coeff * radial * X
            assert len(terms) == 13
            first = sum(terms.values())
            k0, k2 = vals[2], vals[1]
            common = (
                4
                * (-i) ** m
                * mp.exp(-i * pi * sigma * gamma / 2)
                * mp.gamma(gamma)
                * mp.gamma(L)
                / mp.gamma(1 - h)
            )
            other = common * (
                mp.sin(pi * a) * mp.sin(pi * (l1 + l2) / 2) * k0
                + (-1) ** m2 * mp.sin(pi * (a + l2 / 2)) * mp.sin(pi * l1 / 2) * k2
            )
            err.append(abs(first - other) / max(abs(first), abs(other)))
            minabs.append(abs(first))
    assert max(err) < mp.mpf("1e-36") and min(minabs) > mp.mpf("1e-6"), (max(err), min(minabs))
    return dict(
        args=entry,
        comparisons=len(err),
        cells=len(terms),
        min_absolute=mp.nstr(min(minabs), 14),
        relative_below="1e-36",
        integrals=[mp.nstr(v, 24) for v in vals],
    )


def length_check():
    # Series resistors S,W1,W2,A. Compare inverted grounded matrix with conditional covariance.
    tests = 0
    for a in (F(1, 7), F(2, 5), F(4, 9)):
        for t1, t2 in ((F(1, 3), F(2, 3)), (F(1, 50), F(25, 7)), (F(2), F(5))):
            r1 = t1 * a / (1 + t1 * a)
            r2 = t2 * a / (1 + t2 * a)
            l1 = r1 / a
            l2 = (r2 - r1) / a
            l3 = (1 - r2) / a

            def voltage(j):
                # Inject at W2. Other two branches have total conductance 1-a.
                return (1 - r2) * (1 + j * (1 - a))

            v = (1 - r2, voltage(l1), voltage(l1 + l2))
            assert v[0] * (1 - a) + (v[0] - v[1]) / l1 == 0
            assert (v[1] - v[0]) / l1 + (v[1] - v[2]) / l2 == 0
            assert (v[2] - v[1]) / l2 + v[2] / l3 == 1
            assert v[1] == (1 + t1) / ((1 + t1 * a) * (1 + t2 * a))
            tests += 1
    return tests


def compute():
    entries = [
        ["0.13", "0.16", "0.17", "0.08", "0.12", "0.6", "2.25"],
        ["0.21", "0.12", "0.15", "-0.05", "0.13", "1.3", "1.8"],
        ["0.24", "0.14", "0.22", "-0.08", "-0.11", "0.21", "4.1"],
    ]
    with mp.workdps(60):
        return dict(
            length=length_check(),
            parameters=["alpha", "beta", "b", "mu1", "mu2", "t1", "t2"],
            checks=[test(row) for row in entries],
        )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, default=RESULTS)
    cfg = ap.parse_args()
    row = compute()
    save_result("same_arm.json", row, cfg.out)
    print(row)
