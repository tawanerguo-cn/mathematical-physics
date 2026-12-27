"""Section 27 and 28. Two evaluations of the double-soft coefficient.

Only elementary shifts of Gamma arguments, reflection and rational arithmetic
are needed for the exact comparison. No fit to angular data is involved.
"""

import argparse
from pathlib import Path
import sympy as s
import mpmath as mp
from common import RESULTS, save_result

b = s.Symbol("b")


def kernel(t, g, bet, pi, sine):
    h = 1 + t
    d = -2 * t
    Y = 1 + 4 * t
    S = 2 * Y
    T = 2 + 7 * t
    q = 1 - 10 * t
    eta = 3 + 2 * t
    k = 5 * h - 12
    u = -2 - 5 * t
    gamma = -1 - 6 * t
    p = 1 + 2 * t
    X = lambda c: g(h - 1) ** 2 * g(h - c) * g(2 + c - 2 * h) / (g(c) * g(3 * h - 2 - c))
    # Compute the direct f-chart integral with the physical kernel.
    real_f = (
        g(h - d) ** 2
        * g(h - 1)
        * g(h - T)
        * g(T - 2)
        / (g(h) * g(T))
        * bet(u, u)
        * bet(Y, Y)
        / p**2
        * bet(t, t)
        * bet(1 - S, 2)
        * bet(q, eta - q)
        * bet(S, 2 - 2 * q - S)
        * bet(2 * t, 9 * t)
        * bet(1 - q, eta - 1) ** 2
        * g(eta)
        * g(eta - q)
        / g(2 * eta + k - q)
    )
    # The normalization in momentum space takes out 1/Gamma(h) from the recoil.
    G = g(t) * g(Y) ** 2 * g(Y - t) ** 2 * g(gamma) * g(gamma - t) / pi
    common = (
        g(p) ** 2
        * G
        * g(1 - S)
        * X(1 - 8 * t)
        * bet(10 * t, 10 * t)
        * bet(-2 + 12 * t, 7 * t)
        * bet(u, u)
    )
    real = common * sine(gamma - t)
    summed = common * sine(t)
    shift = -bet(10 * t - 1, 10 * t) / bet(10 * t, 10 * t)
    return g(h) * real_f, real, summed, shift, X(1 - 8 * t - 2) / X(1 - 8 * t), common


def canonical(expr):
    """Use Gamma(k+c*b)=Gamma(1+c*b) (1+c*b)_{k-1} for integral k."""

    def reduce(arg):
        arg = s.expand(arg)
        k = arg.subs(b, 0)
        slope = arg.coeff(b)
        assert k.is_Integer and slope.is_Integer
        assert s.expand(arg - k - slope * b) == 0
        g0 = s.S.One if slope == 0 else s.gamma(1 + slope * b, evaluate=False)
        return g0 * s.rf(1 + slope * b, k - 1)

    g = expr.replace(lambda e: e.func == s.gamma, lambda e: reduce(e.args[0]))
    return s.factor(g)


def principal(expr):
    norm = canonical(expr)
    assert not norm.has(s.zoo)
    gamma_terms = {t for t in norm.atoms(s.gamma)}
    for t in gamma_terms:
        assert t.args[0].subs(b, 0) == 1
    rat = s.factor(norm.xreplace({t: s.S.One for t in gamma_terms}))
    return rat.as_leading_term(b)


def algebra():
    ga = lambda x: s.gamma(x, evaluate=False)
    be = lambda x, y: ga(x) * ga(y) / ga(x + y)
    si = lambda x: s.pi / (ga(x) * ga(1 - x))
    direct, real, total, alt, X, _ = kernel(b, ga, be, s.pi, si)
    assert canonical(direct / real) == 1
    ptotal = principal(total)
    assert ptotal == -s.Rational(209, 529200) * b**-8
    assert principal(real) == 7 * ptotal
    alt = canonical(alt)
    assert s.cancel(alt + (20 * b - 1) / (10 * b - 1)) == 0
    tx = canonical(X)
    assert (
        s.cancel(
            tx
            - 9
            * b
            * (1 + 9 * b)
            * 8
            * b
            * (1 + 8 * b)
            / (10 * b * (1 + 10 * b) * 11 * b * (1 + 11 * b))
        )
        == 0
    )
    h = 1 + b
    a = 1 + 4 * b
    gam = -1 - 6 * b
    R = 2 * a
    c = a * (a - b) / ((gam - 1) * (gam - b - 1))
    A0 = s.factor(a + (gam - 1) * c)
    B0 = s.factor(-(gam - 1) * c)
    assert s.cancel(A0 - a**2 / (2 + 7 * b)) == 0
    assert s.cancel(B0 - a * (1 + 3 * b) / (2 + 7 * b)) == 0

    def shift(r, t, i, j):
        return s.factor(s.rf(r, i) * s.rf(t, j) / s.rf(r + t, i + j))

    def frac(i, j):
        return shift(10 * b, 10 * b, i, j)

    def energy(i, j):
        return shift(-2 + 12 * b, 7 * b, i, j)

    def recoil(i, j):
        return shift(-2 - 5 * b, -2 - 5 * b, i, j)

    jfac = s.factor(h * frac(3, 4) + frac(4, 2))
    efac = s.factor(
        4 * h * A0 * energy(7, 2) * recoil(2, 0)
        + (2 * h * energy(7, 2) - energy(7, 3)) * recoil(2, 1) * B0
    )
    qcd = s.factor(-48 / R * tx * jfac * efac)
    qlead = principal(qcd)
    assert qlead == -s.Rational(384, 1045) * b**2
    assert ptotal * qlead == s.Rational(8, 55125) * b**-6
    return dict(
        f_chart_over_real=1,
        scalar_summed_phase_stripped=str(ptotal),
        scalar_real=str(principal(real)),
        scalar_variant_ratio=str(alt),
        transverse_ratio=str(tx),
        A0=str(A0),
        B0=str(B0),
        fraction=str(jfac),
        recoil_energy=str(efac),
        ratio=str(qcd),
        ratio_leading=str(qlead),
        qcd_summed_colour_phase_stripped=str(ptotal * qlead),
    )


def numeric():
    out = []
    with mp.workdps(82):
        for x in ["-0.018", "0.0027", "0.021", "0.177", "0.042+0.053i"]:
            t = mp.mpc("0.042", "0.053") if x.endswith("i") else mp.mpf(x)
            direct, real, total, alt, X, base = kernel(t, mp.gamma, mp.beta, mp.pi, mp.sinpi)
            virt = -base * mp.expjpi(t) * mp.sinpi(-1 - 6 * t)
            joined = total * mp.expjpi(-6 * t)
            err = max(abs(direct / real - 1), abs((real + virt) / joined - 1))
            assert err < mp.mpf("1e-72")
            out.append(
                dict(
                    b=x,
                    real=mp.nstr(real, 26),
                    virtual=mp.nstr(virt, 26),
                    joined=mp.nstr(joined, 26),
                    relative_error_below="1e-72",
                )
            )
    return out


def compute():
    return dict(symbolic=algebra(), numerical=numeric())


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--out", type=Path, default=RESULTS)
    data = compute()
    save_result("soft6_gamma.json", data, p.parse_args().out)
    print(data["symbolic"])
