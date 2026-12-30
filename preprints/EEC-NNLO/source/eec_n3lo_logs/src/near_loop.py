"""Checks of the two-body moments, real-cut phases and double-pole tensor in §67."""
import argparse
from pathlib import Path

import mpmath as mp
import sympy as sp
from sympy.physics.matrices import mgamma

from common import RESULTS, digest, save_result


def spin_test():
    """An explicit massless Dirac line at the endpoint of the virtual triangle."""
    t = sp.Symbol("t")
    eta = [1, -1, -1, -1]
    gamma = [mgamma(i) for i in range(4)]
    zero = sp.zeros(4)

    def slash(p):
        return sum((p[i] * eta[i] * gamma[i] for i in range(4)), zero)

    def mass2(p):
        return sp.cancel(sum(eta[i] * p[i] ** 2 for i in range(4)))

    p = sp.Matrix([t, t, 0, 0])
    ql = sp.Matrix([1, 0, 0, 1])
    qpl = ql + p
    a = mass2(qpl)
    C = 1 + t / 2
    qr = ql + sp.Matrix([-1, 0, 0, 1]) * a / (4 * C)
    qpr = qr + p
    assert a == 2 * t and sp.cancel(mass2(qr) + a / C) == 0
    assert mass2(qpr) == mass2(ql) == mass2(p) == 0

    def vertex(mu, q, Q, k):
        m = q - k
        B = sp.zeros(4)
        for i in range(4):
            for j in range(4):
                scalar = (
                    (i == j) * eta[i] * (2 * m + p)[mu]
                    + (j == mu) * eta[i] * (p - m)[i]
                    - (i == mu) * eta[j] * (m + 2 * p)[j]
                )
                if scalar != 0:
                    B += scalar * gamma[i] * slash(k) * gamma[j]
        return slash(Q) * B * slash(q)

    def same(m, n):
        return (m - n).applyfunc(sp.cancel) == zero

    for mu, g in enumerate(gamma):
        left = vertex(mu, ql, qpl, ql)
        right = vertex(mu, qr, qpr, qpr)
        assert same(left, 2 * a * (ql[mu] * slash(ql) - slash(qpl) * g * slash(ql)))
        assert same(right, 2 * a / C * (slash(qpr) * g * slash(qr) - qpr[mu] * slash(qpr)))
        lin = (left - C * right).diff(t).subs(t, 0)
        assert same(lin, -8 * ql[mu] * slash(ql))
    return dict(matrices=4, entries_per_matrix=16, coefficient_of_a_q_slash_q=-4)


def real_cut_test(b0, x0):
    # The reference integrals use the full t-axis. The second angular family
    # x**(1-b) is removed only after quadrature.
    b, x = mp.mpf(b0), mp.mpf(x0)
    pi = mp.pi
    S = mp.sin(pi * b)
    phase = mp.exp(1j * pi * b)

    def check(value, target):
        assert abs(value - target) < mp.mpf("1e-20") * (1 + abs(target)), (value, target)

    def unit(f):
        # The same substitution resolves both endpoint exponents > 0.
        return mp.quad(lambda w: f(w**6) * 6 * w**5, [0, mp.mpf("0.75"), 1])

    def both(f):
        return unit(lambda w: f(w / 2) / 2) + unit(lambda w: f(1 - w / 2) / 2)

    # Null contractions Z=R at t=1. Compare moments normalized to m=0.
    for m in range(6):
        moment = both(lambda z: z ** (b + m - 1) * (1 - z) ** b)
        check(moment / mp.beta(b, 1 + b), mp.rf(b, m) / mp.rf(1 + 2 * b, m))

    def half(f):
        return unit(f) + unit(lambda w: f(1 / w) / w**2)

    beta = half(lambda t: t ** (b - 1) / (1 + t))
    pv = unit(lambda w: (w ** (b - 1) - w ** (-b)) / (1 - w) if w != 1 else 1 - 2 * b)
    check(beta, pi / S)
    check((pv + 1j * pi) / beta, phase)
    for sign in (1, -1):
        c = 1 + sign * x
        leading = c if sign == 1 else mp.mpf(1)
        factor = mp.mpf(1) if sign == 1 else c
        integral = half(
            lambda t: factor * t ** (b - 1) / ((1 + leading * t) * (1 + x * t))
        )
        val = integral * S / pi
        check(val, leading ** (1 - b) - x ** (1 - b))
    return dict(b=b0, x=x0, moment_ranks=list(range(6)), real_directions=2, pv=True)


def compute():
    with mp.workdps(55):
        samples = [real_cut_test(b, x) for b, x in (("0.32", "0.13"), ("0.61", "0.08"))]
    return dict(spin=spin_test(), quadrature=samples, tolerance="1e-20 * (1 + abs(reference))")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS)
    args = parser.parse_args()
    output = compute()
    save_result("near_loop.json", output, args.out)
    print(digest(output))
