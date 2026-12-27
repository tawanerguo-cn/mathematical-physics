"""Exact positive-logarithm tower at fixed angular power (section 40).

The analytic input is the spin-dependent decay integral in section 7.
No lower-order result file is read. Z_p_q_... denotes a convergent multiple
zeta value (strictly decreasing indices), when the weight exceeds four.
"""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
from math import comb, factorial as fac
from pathlib import Path

import sympy as sp

from common import RESULTS, save_result


def choose(m, k):
    return comb(m, k) if m >= 0 else (-1) ** k * comb(k - m - 1, k)


def sign(k):
    return 1 if k % 2 == 0 else -1


def mul(a, b):
    assert len(a) == len(b)
    return tuple(sum(a[i] * b[k - i] for i in range(k + 1)) for k in range(len(a)))


def times(a, c):
    return tuple(x * c for x in a)


def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def unit(n, c=1):
    return (F(c),) + (F(0),) * n


def lin(offset, slope, n, power=1):
    if not offset:
        assert power >= 0
        return tuple(F(slope) ** k if k == power else F(0) for k in range(n + 1))
    return tuple(choose(power, k) * F(offset) ** (power - k) * F(slope) ** k for k in range(n + 1))


def rf(offset, slope, count, n, power=1):
    result = unit(n)
    for i in range(count):
        result = mul(result, lin(offset + i, slope, n, power))
    return result


def exp_series(log):
    a = [sp.Integer(1)]
    for k in range(1, len(log)):
        a.append(sp.expand(sum(i * log[i] * a[k - i] for i in range(1, k + 1)) / sp.Integer(k)))
    return tuple(a)


def gamma_factor(n, coeff, linear=0):
    # exp(linear*v) * product Gamma(1+s*v)^m. Euler constants cancel.
    assert sum(s * m for s, m in coeff.items()) == 0
    terms = [sp.S.Zero]
    for k in range(1, n + 1):
        terms.append(
            linear if k == 1 else sign(k) * sp.zeta(k) * sum(m * s**k for s, m in coeff.items()) / k
        )
    return exp_series(terms)


def mzv(word):
    assert word[0] >= 2
    if len(word) == 1:
        return sp.zeta(word[0])
    known = {
        (2, 1): sp.zeta(3),
        (2, 1, 1): sp.zeta(4),
        (2, 2): 3 * sp.zeta(4) / 4,
        (3, 1): sp.zeta(4) / 4,
    }
    return known.get(word, sp.Symbol("Z_" + "_".join(map(str, word))))


@lru_cache(None)
def compositions(q):
    # Coefficients of product_l (1+v/l)^2/(1+3v/l) in a strict sum basis.
    if q == 0:
        return (((), 1),)
    return tuple(
        ((r,) + w, (-1 if r == 1 else 4 * (-3) ** (r - 2)) * a)
        for r in range(1, q + 1)
        for w, a in compositions(q - r)
    )


def universal(n):
    """MZV coefficients of V, the highest-weight contribution for all powers."""
    scalar = gamma_factor(n, {1: 3, 3: -1})
    denom = mul(lin(1, 2, n, -1), lin(1, 3, n, -1))
    out = [
        sum(
            denom[i] * a * mzv((2 + i,) + word) for i in range(j + 1) for word, a in compositions(j - i)
        )
        for j in range(n + 1)
    ]
    return tuple(map(sp.expand, mul(scalar, out)))


@lru_cache(None)
def shifted(word, d, p):
    """Finite part of sum_{l>=0} H_l(word)/(l+d)^p, using a common cutoff."""
    assert d >= 1 and p >= 1
    if d == 1:
        return mzv((p,) + word) if p > 1 else sp.S.Zero
    value = shifted(word, d - 1, p)
    if not word:
        return value - sp.Rational(1, (d - 1) ** p)
    q, tail = word[0], word[1:]
    for i in range(q):
        value -= choose(-p, i) * sp.Rational(1, d - 1) ** (p + i) * shifted(tail, 1, q - i)
    for i in range(p):
        value -= choose(-q, i) * sp.Rational(1, 1 - d) ** (q + i) * shifted(tail, d, p - i)
    return sp.expand(value)


def terms():
    # (d power, coefficient, t, A, h, r, U, x, 1+rho*x) in B1,B3.
    yield (1, 2, 0, 0, 0, 0, 0, 0, 1)
    yield (1, 2, 2, 0, 0, 0, 0, 0, 1)
    for k in (1, 0):
        yield (1, 2, 1, 1, 0, 1, 0, 0, k)
    for k in (1, 0, -1):
        yield (1, 2 if k == 0 else 1, 0, 2, 0, 2, 0, 0, k)
    for k in (2, 1):
        yield (1, 4, 0, 0, -1, 2, 0, -1, k)
    yield (1, 4, 0, 1, 1, 0, 1, 1, 0)
    yield (1, 2, 1, 1, 1, 0, 1, 1, 0)
    yield (1, 4, 0, 0, 0, 2, 2, 0, 1)
    yield (1, 4, 0, 1, 1, 1, 2, 1, 0)
    yield (1, 3, 0, 2, 2, 0, 2, 2, -1)
    for k in (0, 1):
        yield (3, -2, 0, 2, 1, 0, 0, k + 1, 1)
        yield (3, -4, 0, 1, 0, 1, 0, k, 2)
        yield (3, -4, 0, 0, -1, 2, 0, k - 1, 3)


def kernels(N, n):
    """Expand at fixed x, t, h to z^N. n is the order in the Mellin variable."""
    items = defaultdict(lambda: unit(n, 0))
    for d, c, t, A, h, r, U, x, R in terms():
        for j in range(N - U + 1):
            a = x + j
            m = 3 + r - j
            P, Q, H = 3 + t + r + U, A + U + j, 1 + h + r
            w = times(rf(1 - R, 1, j, n), F(c * sign(j + a), fac(j) * (2 if d == 3 else 1)))
            for i in range(N - U - j + 1):
                pref = times(mul(w, rf(1 + U + j, 1, i, n)), F(1, fac(i)))
                for k in range(N - U - j - i + 1):
                    v = N - U - j - i - k
                    g = choose(-m, k) * sign(k + v) * choose(m - 1, v)
                    if g:
                        key = d, P + i + k, Q, H, m + k, a
                        items[key] = add(items[key], times(pref, g))
    return {k: v for k, v in items.items() if any(v)}


def poch(factors, count, slope, mult):
    # (l+1+slope*v)_count^mult for arbitrary integral count.
    for j in range(min(count, 0) + 1, max(count, 0) + 1):
        factors[j, slope] += mult * (1 if count >= 0 else -1)


@lru_cache(None)
def partial(factors, n):
    """Local Laurent expansions at l=-d, before evaluating any harmonic sum."""
    result = Counter()
    for d in sorted({i for i, _, m in factors if m < 0}):
        assert d > 0
        order = sum(m for i, s, m in factors if i == d)
        assert order >= -2
        if order == -2:
            assert [(s, m) for i, s, m in factors if i == d] == [(2, -1), (3, -1)]
        if order >= n:
            continue
        root = unit(n)
        # X=l+d; factors on this root give X^order * root(v/X).
        for i, s, m in factors:
            if i == d:
                root = mul(root, lin(1, s, n, m))
        # Only X^a v^b with a<=n-order-1 and b<=n can contribute a pole.
        max_a = n - order - 1
        series = {(0, 0): F(1)}
        for i, s, m in factors:
            if i == d:
                continue
            layer = {}
            for a in range(max_a + 1):
                for b in range(n + 1):
                    c = choose(m, a + b) * comb(a + b, b) * s**b
                    if c:
                        layer[a, b] = c * F(i - d) ** (m - a - b)
            temp = defaultdict(F)
            for (a, b), c in series.items():
                for (aa, bb), v in layer.items():
                    if a + aa <= max_a and b + bb <= n:
                        temp[a + aa, b + bb] += c * v
            series = temp
        for (a, b), c in series.items():
            for j in range(b, n + 1):
                p = j - b - a - order
                if p > 0:
                    result[j, d, p] += c * root[j - b]
    assert all(
        sum(c for (j, d, p), c in result.items() if j == k and p == 1) == 0 for k in range(n + 1)
    )
    return tuple((j, d, p, c) for (j, d, p), c in result.items() if c)


def mixed(N, n):
    table = kernels(N, n)
    beta = unit(n, 0)
    finite = unit(n, 0)
    poles = Counter()
    for (d, P, Q, H, m, a), pref in table.items():
        assert P >= m and H >= 1
        if d == 3:
            # The endpoint term at h=1 is an ordinary beta integral.
            t = mul(pref, rf(1, 1, P - m, n))
            t = mul(mul(t, rf(1, 2, Q, n)), rf(1, 3, P - m + Q + 1, n, -1))
            beta = add(beta, t)
            pref = times(pref, -1)
            H -= 1
            a -= 1
        pref = mul(pref, rf(1, 1, P, n))
        f = Counter()
        poch(f, Q, 2, 1)
        poch(f, H, 1, 2)
        poch(f, P + Q + 1, 3, -1)
        poch(f, H + a, 2, -1)
        poch(f, H + 1 - a, 0, -1)
        if d == 3:
            f[H + 1, 1] += 1
        if m <= 0:
            u = unit(n)
            for l in range(1 - m):
                if l:
                    u = mul(mul(u, lin(l, 1, n, 2)), times(lin(l, 3, n, -1), F(1, l)))
                v = times(mul(u, pref), sign(l) * comb(-m, l))
                for (i, s), power in f.items():
                    if power:
                        v = mul(v, lin(l + i, s, n, power))
                finite = add(finite, v)
        else:
            poch(f, m - 1, 0, 1)
            pref = times(pref, F(1, fac(m - 1)))
            key = tuple(sorted((i, s, v) for (i, s), v in f.items() if v))
            for j, i, p, c in partial(key, n):
                for k in range(n - j + 1):
                    poles[j + k, i, p] += pref[k] * c
    acc = list(finite)
    for (j, i, p), c in poles.items():
        if c:
            for k in range(n - j + 1):
                for word, weight in compositions(k):
                    acc[j + k] += sp.Rational(c) * weight * shifted(word, i, p)
    ps = add(mul(acc, gamma_factor(n, {1: 3, 3: -1})), mul(beta, gamma_factor(n, {1: 1, 2: 1, 3: -1})))
    common = gamma_factor(n, {}, -sp.Rational(5, 3))
    return tuple(sp.expand(v * sp.Rational(3, 2)) for v in mul(ps, common))


@lru_cache(None)
def sphere():
    """[H^b Lambda^l] of each P_j as Laurent polynomials in R."""
    R, H, L = sp.symbols("R H L")
    T = (R**2 - 3) * L + 6 * R
    U = (R**4 - 2 * R**2 + 3) * L + 2 * R**3 - 6 * R
    I = [
        4 * L / R,
        -4 * L / R,
        2 * (2 - R**2) * L / R - 4,
        (R**2 - 1) * L / R,
        (R**2 - 1) ** 2 * L / (4 * R),
    ]
    D = [-16 * T, 16 * T, 8 * U, -4 * (R**2 - 1) * T, -((R**2 - 1) ** 2) * T]
    entries = {}
    for j in range(2, 7):
        form = sp.expand(I[j - 2] + (3 * H / R**2 - 1) * D[j - 2] / (32 * R**3))
        for b in (0, 1):
            for l in (0, 1):
                terms = sp.Add.make_args(form.coeff(H, b).coeff(L, l))
                entries[j, b, l] = [(F(a), int(p)) for a, p in (t.as_coeff_exponent(R) for t in terms)]
    return entries


@lru_cache(None)
def rpow(p, k):
    v = F(1)
    for i in range(k):
        v *= F(2 * i - p, 2 * i + 2)
    return v


def ss(N, n):
    """Spherical SS kernel from (8)-(10), expanded independently of any stored table."""
    E = [0] * (n + 1)
    S = [0] * (n + 1)
    for b in (0, 1):
        w = times(mul(rf(1, 1, N + 1, n + 1), rf(F(1, 2), 1, N + b + 2, n + 1, -1)), F(1, 2 ** (b + 1)))
        w = mul(w, gamma_factor(n + 1, {1: 2, 2: -1}))
        wp = [(i + 1) * w[i + 1] for i in range(n + 1)]
        w = w[: n + 1]
        a0, a1 = unit(n, 0), unit(n, 0)
        for j in range(2, 7):
            for m in range(N + 1):
                k = (
                    lin(j, 2, n + 1, -1)
                    if m == 0
                    else times(rf(j + m + 1, 2, m - 1, n + 1), F(1, 4**m * fac(m)))
                )
                # Twice the coefficient with an extra log K.
                deriv = tuple((i + 1) * k[i + 1] for i in range(n + 1))
                k = k[: n + 1]
                log = add(deriv, times(mul(k, lin(j, 2, n, -1)), 2))
                c, d = [sum(a * rpow(p, N - m) for a, p in sphere()[j, b, l]) for l in (0, 1)]
                a1 = add(a1, times(k, d))
                a0 = add(a0, add(times(k, c), times(log, -d)))
        S = add(S, times(mul(a1, w), -1))
        E = add(E, add(mul(a0, w), times(mul(a1, wp), -1)))
    pref = times(gamma_factor(n, {1: -1, -1: -1}, -sp.Rational(5, 3)), F(1, 8))
    return tuple(tuple(sp.expand(v) for v in mul(pref, vals)) for vals in (E, S))


def row(power, k):
    assert power >= -1 and k >= 2
    N, n = power + 1, k - 2
    ps = mixed(N, n)
    E, D = ss(N, n)
    C = add(ps, (0,) + E[:-1])
    out = {}
    for m in range(1, k):
        for j in range(1, m + 1):
            f = sp.Rational(2, 3) ** m * comb(m, j) * fac(m - j)
            out[f"a{m + 1}_L{j}"] = sp.expand(f * (C[m - j] + j * D[m - j]))
    return ps, E, D, out


def kernel_check():
    t, h, r, U, x, R = sp.symbols("t h r U x R")
    A = 1 - t
    u = A * h * U * x / R
    p = 2 * r * U + u
    q = r * (1 + 1 / R)
    B1 = R * (A**2 + 2 * (2 + u) * (t + u) + p**2 + A**2 * (q - 1) ** 2 + 2 * A * q * p / u)
    B3 = -(1 + x) * R**2 * A / U * (u + p**2 / u)
    for d, expr in ((1, B1), (3, B3)):
        check = sum(
            c * t**i * A**j * h**k * r**l * U**m * x**a * R**b
            for e, c, i, j, k, l, m, a, b in terms()
            if d == e
        )
        assert sp.cancel(expr - check) == 0


def collinear():
    """Separate NNLL leading-power check, Dixon-Moult-Zhu (1905.01310)."""
    q = sp.Rational
    z2 = sp.zeta(2)
    q20 = q(9, 5) * z2 + q(703847, 24000)
    g20 = -q(8, 15) * z2 + q(2344, 1125)
    g21, g22 = -q(68, 75), q(4, 15)
    g31, g32, g33 = 2 * g20 - q(172, 1125), 2 * g21, 2 * g22

    def mixing(a, b, c):
        return -q(7, 6) * a + q(49, 36) * b - q(331, 216) * c

    q31 = q(4, 3) * q20 + mixing(g20, g21, g22) - q(105799, 162000)
    q42 = 2 * q31 + mixing(g31, g32, g33)
    return sp.expand(q42 / 4 - q(71, 96) * g32 + (q(31, 16) - q(7, 12) * z2) * g33)


def compute():
    kernel_check()
    values = {}
    q, pi, z3 = sp.Rational, sp.pi, sp.zeta(3)
    lp = collinear()
    top = universal(2)
    assert top == (sp.zeta(2), -6 * z3, 67 * sp.zeta(4) / 4)
    # External and previous lower-order numbers are used only after evaluating
    # the moments. They are not inputs to row(), mixed() or ss().
    checks = {
        "a2_L1": [q(53, 120), q(86501, 6300) - 4 * pi**2 / 3, -q(3967303, 18900) + 64 * pi**2 / 3],
        "a3_L1": [
            -q(8867, 2700),
            -q(8572073, 198450) - 104 * pi**2 / 27 + 64 * z3,
            q(1563018227, 1786050) + 320 * pi**2 / 9 - 1024 * z3,
        ],
        "a4_L2": [
            -q(659, 225),
            -q(42594499, 992250) - 104 * pi**2 / 27 + 64 * z3,
            q(5211309829, 5953500) + 320 * pi**2 / 9 - 1024 * z3,
        ],
        "a4_L3": [q(13, 90), q(85847, 14175) - 16 * pi**2 / 27, -q(440999, 4725) + 256 * pi**2 / 27],
    }
    for i in (-1, 0, 1):
        ps, E, D, logs = row(i, 4)
        for key, target in checks.items():
            assert sp.expand(logs[key] - target[i + 1]) == 0
        if i == -1:
            assert sp.expand(logs["a4_L1"] - lp) == 0
        for j, t in enumerate(top):
            remainder = sp.expand(ps[j] - [0, -12, 192][i + 1] * t)
            assert not remainder.coeff((pi**2, z3, pi**4)[j])
        values[str(i)] = dict(
            PS=list(map(str, ps)),
            SS_E=list(map(str, E)),
            SS_D=list(map(str, D)),
            logs={k: str(v) for k, v in logs.items()},
            L1_decimal=str(logs["a4_L1"].evalf(28)),
        )
    return dict(
        convention="Born-normalized dz; [a^k C_F (T_F n_f)^(k-1)]",
        series="Taylor coefficients in nu, including exp(-5 nu/3)",
        collinear_a4_L1=str(lp),
        exact_section7_comparisons=3 * len(checks),
        universal_V=list(map(str, top)),
        coefficients=values,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    data = compute()
    save_result("mixed_moments.json", data, p.parse_args().out)
    for n, v in data["coefficients"].items():
        print(n, v["logs"])
