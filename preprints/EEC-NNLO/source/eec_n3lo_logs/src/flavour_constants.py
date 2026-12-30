"""Section 42. Exact highest-flavour constant terms from the decay moment.

The three-body and NLO formulas and the archived NNLO JSON are checks only.
Use constants(n,k) for powers z^n and orders 1 through k. Positive logarithms
are supplied separately by mixed_moments.row(n,k).
"""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
from math import comb, factorial as fac, prod
from pathlib import Path

import sympy as sp

from common import RESULTS, ROOT, digest, read_result, save_result
from mixed_moments import add, choose, gamma_factor, lin, mixed, mul, rf, sign, ss, times, unit


def coeff(p, i):
    """[x^i] (1-x)^(-p)."""
    return sign(i) * choose(-p, i)


def legendre(j, i):
    return sign(i) * comb(j, i) * comb(j + i, i)


def dpoly(branch, j, i):
    if branch == 0:
        return int(j == i == 0)
    if branch == 1:
        return legendre(j, i)
    assert branch == 3
    z = -(i + 1) * (legendre(j + 1, i + 1) + legendre(j, i + 1))
    assert z % 2 == 0
    return z // 2


@lru_cache(None)
def ps_terms():
    """Exact Laurent decomposition, including the prefactors W^-1 lambda^-1."""
    t, A, r, U, W, l = sp.symbols("t A r U W l")
    b0 = 2 * (U * (1 - l) + W * l) - 4 - 4 * r * U - 4 * A * r * l - r * l - r * (2 - l) ** 2 / l
    b1 = (
        2 * (1 + t**2)
        + 2 * A * t * r * (2 - l)
        + A**2 * r**2 * (2 - l) ** 2
        + (4 + 2 * t) * A * r * l
        + 3 * A**2 * r**2 * l**2
        + 4 * r**2 * U * (U + A * l)
        + 4 * r * U * (2 - l) / l
    ) / (W * l)
    b3 = -r * (2 * A**2 * l + 4 * A * U + 4 * U**2 / l) / (W**2 * l**2)
    u = A * r * l
    P, Q = 2 * r * U + u, r * (2 - l)
    checks = (
        2 * (U * (1 - l) + W * l) - 2 * P - 2 * (2 + u) - u / A - A * Q**2 / u,
        (A**2 + 2 * (2 + u) * (t + u) + P**2 + A**2 * (Q - 1) ** 2 + 2 * A * Q * P / u) / (W * l),
        -A * (u + P**2 / u) / (W**2 * l**2),
    )
    out = []
    for kind, b, raw in zip((0, 1, 3), (b0, b1, b3), checks):
        assert sp.cancel((b - raw).subs(A, 1 - t)) == 0
        for term in sp.Add.make_args(sp.expand(b)):
            c, p = term.as_coeff_Mul()
            powers = p.as_powers_dict()
            out.append((kind, int(c), *(int(powers[x]) for x in (t, A, r, U, W, l))))
    return tuple(out)


@lru_cache(None)
def lambda_integral(a, j, k):
    """The beta integral multiplied by nu, after its endpoint pole cancels."""
    f = unit(k, fac(j))
    pole = False
    for d in range(a - j, a + 1):
        if d:
            f = mul(f, lin(d, 1, k, -1))
        else:
            pole = True
    return f if pole else mul(f, lin(0, 1, k))


def records(n, k):
    table = defaultdict(lambda: unit(k, 0))
    if n < 0:
        return table
    # PP: coefficient, z, 1-z, A, (1-r) extra, D^-1, K^-1.
    for c, v, b, Q, R, p, m in (
        (F(1, 2), 0, 1, 1, 0, 4, 0),
        (F(1, 2), 0, 1, 3, 0, 2, 2),
        (1, 1, 0, 2, 0, 3, 1),
        (1, 1, 0, 3, 1, 3, 1),
    ):
        for u in range(b + 1):
            top = n - v - u
            for j in range(top + 1):
                g = c * sign(u) * coeff(p, top - j) * coeff(m, j)
                if g:
                    key = ("PP", 3 + top, Q, R, m + j)
                    table[key] = add(table[key], unit(k, g))
    # PS: the Legendre degree j contributes p^j, its i-th term gives (r/W)^i.
    for kind, c, t, A, r, U, W, l in ps_terms():
        for j in range((n - U + 1) if kind else int(n >= U)):
            v = times(lambda_integral(l, j, k), F(3 * c, 2))
            for i in range(j + 1):
                m = j + i - W
                p = 3 + U + j - m
                top = n - U - j
                h = dpoly(kind, j, i)
                for u in range(top + 1):
                    g = h * coeff(p, top - u) * coeff(m, u)
                    if g:
                        key = ("PS", 2 + n + t, 1 + A + U + j, 1 + r + i, m + u)
                        table[key] = add(table[key], times(v, g))
    return {key: v for key, v in table.items() if any(v)}


@lru_cache(None)
def basis(max_d, k):
    """T_d=S_1(d)-1/nu, Q_d+W*R_d=S_2(d); series in nu through order k."""
    table = {}
    t, q, r = unit(k, 0), unit(k, 0), unit(k)
    for d in range(1, max_d + 1):
        table[d] = t, q, r
        inv, inv2, inv3 = (lin(d, 1, k, -p) for p in (1, 2, 3))
        ratio = times(inv, d)
        q = add(
            add(mul(ratio, q), times(mul(mul(lin(0, 1, k), inv2), t), -1)), mul(lin(-d, 1, k), inv3)
        )
        t = add(mul(ratio, t), times(inv2, -d))
        r = mul(ratio, r)
    return table


def evaluate(kind, P, Q, H, m, k):
    """Taylor coefficients of the two rational functions, before the outer factor."""
    if kind == "PP":
        scalar = times(rf(0, 1, H, k), fac(P))
        num, den = 3, 3 + H
    else:
        assert kind == "PS"
        scalar = times(rf(1, 1, H, k), fac(P))
        num, den = 0, 1 + H
    poles = Counter(range(Q + 1, Q + P + 2))
    poles.update(range(1, den + 1))
    f, g = unit(k, 0), unit(k, 0)
    if m <= 0:
        for l in range(1 - m):
            x = times(rf(l + 1, 1, den, k, -1), coeff(m, l) * prod(range(l + 1, l + 1 + num)))
            x = mul(x, rf(l + 1 + Q, 1, P + 1, k, -1))
            x = mul(x, times(rf(1, 1, l, k, -1), fac(l)))
            f = add(f, x)
    else:
        # Partial fractions in s=l+nu. Roots never move relative to one another.
        numerators = list(range(1, m)) + list(range(1, num + 1))
        assert sum(poles.values()) - len(numerators) >= 2
        scalar = times(scalar, F(1, fac(m - 1)))
        S = basis(max(poles), k)
        residue = unit(k, 0)
        for d, order in poles.items():
            assert order in (1, 2)
            u, du = unit(k), unit(k, 0)
            for a in numerators:
                x = lin(a - d, -1, k)
                du = add(mul(du, x), u)
                u = mul(u, x)
            D = prod((a - d) ** count for a, count in poles.items() if a != d)
            slope = sum(F(count, a - d) for a, count in poles.items() if a != d)
            lead = times(u, F(1, D))
            t, q, r = S[d]
            if order == 2:
                f = add(f, mul(lead, q))
                g = add(g, mul(lead, r))
                lead = add(times(du, F(1, D)), times(lead, -slope))
            f = add(f, mul(lead, t))
            residue = add(residue, lead)
        assert not any(residue)
    return mul(scalar, f), mul(scalar, g)


def ordinary(n, k):
    """[z^n] H, with its rational and alternating-trigamma parts."""
    a, b = unit(k, 0), unit(k, 0)
    for key, coef in records(n, k).items():
        f, g = evaluate(*key, k)
        a = add(a, mul(coef, f))
        b = add(b, mul(coef, g))
    W = tuple(
        2 * sign(j) * (j + 1) * (1 - sp.Rational(1, 2 ** (j + 1))) * sp.zeta(j + 2)
        for j in range(k + 1)
    )
    factor = gamma_factor(k, {1: -1, -1: -1}, -sp.Rational(5, 3))
    series = mul(factor, add(a, mul(b, W)))
    return a, b, tuple(map(sp.expand, series))


def reduce_weight_five(x):
    z23, z5 = sp.zeta(2) * sp.zeta(3), sp.zeta(5)
    words = {"4_1": 2 * z5 - z23, "3_2": 3 * z23 - 11 * z5 / 2, "2_3": 9 * z5 / 2 - 2 * z23}
    for a, b in (("3_1_1", "4_1"), ("2_2_1", "3_2"), ("2_1_2", "2_3")):
        words[a] = words[b]
    words["2_1_1_1"] = z5
    return sp.expand(x.xreplace({sp.Symbol("Z_" + a): b for a, b in words.items()}))


def details(n, k):
    assert n >= -1 and k >= 1
    a, b, H = ordinary(n, k - 1)
    ps = mixed(n + 1, k - 1)
    E = ss(n + 1, k - 2)[0] if k >= 2 else ()
    C = add(ps, (0,) + E)
    values = [reduce_weight_five(sp.Rational(2, 3) ** m * fac(m) * (H[m] + C[m])) for m in range(k)]
    return a, b, H, values


def constants(n, k):
    return details(n, k)[-1]


def public_nlo(n):
    """Constant part of twice Dixon et al. arXiv:1801.03219, eq. (15a)."""
    q = sp.Rational
    z2, z3 = sp.zeta(2), sp.zeta(3)

    def v(i):
        if i < 0:
            return 0
        return z2 if i == 0 else sp.harmonic(i) / i

    def w(i):
        if i == 0:
            return 6 * z3
        li3 = sum(sign(k) * comb(i - 1, k - 1) * q(1, k**3) for k in range(1, i + 1))
        return -6 * li3 - 2 * sum(v(i - k) / sp.Integer(k) for k in range(1, i + 1))

    def take(poly, shift, fun, geometric=False):
        return sum(
            c * (sum(fun(j) for j in range(i + 1)) if geometric else fun(i))
            for k, c in enumerate(poly)
            for i in [n + shift - k]
            if i >= 0
        )

    out = -take([2050, -4115, 1825, 48, -1568, 8852, -14400, 7200], 4, lambda i: int(i == 0), True) * q(
        1, 144
    )
    out -= (
        take(
            [1801, -4801, 3269, -489, -100, 10960, -77700, 193040, -198000, 72000],
            5,
            lambda i: -q(1, i) if i else 0,
            True,
        )
        / 360
    )
    out += take([9, -24, 18, -4, 0, 0, 0, -1], 5, lambda i: 2 * v(i), True) / 6
    out -= (
        take([187, -222, 72, 0, 0, 920, -7840, 18000, -12000], 5, lambda i: -q(2, i * i) if i else z2)
        / 60
    )
    out += take([1, -3], 3, lambda i: q(4, (2 * i + 1) ** 2)) / 48
    out += take([7, 71, -66, 8], 5, lambda i: z2 if i == 0 else 0, True) / 60
    out += 2 * take([1, -16, 66, -100, 50], 0, w)
    return sp.expand(2 * out)


def compute():
    import hashlib

    path = ROOT / "evidence" / "v20ffcol.json"
    sha = hashlib.sha256(path.read_bytes()).hexdigest()
    assert sha == "dc82fad082392043675dd9c2a86691a7f602f128ccce271a7c649afa47f52c83"
    prior = read_result(path.name, path.parent)["coefficients"]
    data = {}
    for n in range(-1, 4):
        k = 4 if n <= 1 else 3
        a, b, H, values = details(n, k)
        tree = (
            sp.harmonic(n + 2)
            - sp.Rational(3, 2)
            + sp.Rational(3 * (n * n + 10 * n + 19), (n + 3) * (n + 4) * (n + 5))
        )
        assert sp.expand(values[0] - tree) == 0, (n, values[0], tree)
        assert sp.expand(values[1] - public_nlo(n)) == 0, (n, values[1], public_nlo(n))
        assert sp.expand(values[2] - sp.sympify(prior[str(n)][0])) == 0, (n, values[2])
        data[str(n)] = dict(
            A=list(map(str, a)),
            B=list(map(str, b)),
            H=list(map(str, H)),
            constants=list(map(str, values)),
        )
        if k == 4:
            data[str(n)]["a4_decimal"] = str(values[3].evalf(28))
    return dict(
        convention="Born-normalized dz, [a^k C_F (T_F n_f)^(k-1) L^0]",
        ordinary="H=exp(-5*nu/3)*sinc(pi*nu)*(A+B*W); A, B, H use Taylor coefficients",
        ordinary_sinc="sinc(x)=sin(x)/x",
        constants_order="k=1,2,...",
        checks=dict(
            tree=len(data),
            public_nlo=len(data),
            archived_nnlo=len(data),
            archived_sha256=sha,
            coefficients_digest=digest(data),
        ),
        coefficients=data,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS)
    args = parser.parse_args()
    report = compute()
    save_result("flavour_constants.json", report, args.out)
    print(report["checks"])
