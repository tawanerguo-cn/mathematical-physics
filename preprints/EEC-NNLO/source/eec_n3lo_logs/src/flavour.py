"""Highest-flavour LL and NLL coefficients for all 322 powers in the NNLO table.

The SS terms are obtained directly from the j=2,...,6 angular integral.
This code does not expand sample numbers fitted to a curve.
"""

from fractions import Fraction as F
from math import prod, comb
from functools import lru_cache
import json, hashlib
import sympy as sym
from common import ROOT, RESULTS, flint_imports, save_result

flint = flint_imports()
Q = flint.fmpq
Poly = flint.fmpq_poly
g = (-8, 128, -528, 800, -400)
a = (-264, 456, -217, -5, -595, 8325, -30260, 40500, -18000)
t = (-88, 108, -33, 0, 0, -460, 3920, -9000, 6000)


def harmonics(N):
    H = [F(0)]
    for i in range(1, N + 1):
        H.append(H[-1] + F(1, i))
    return H


def mixed(n, H):
    out = -F(sum(a[: n + 5]), 45) + sum(F(c, 15 * (n + 5 - i)) for i, c in enumerate(t) if n + 5 > i)
    out += sum(g[i] * H[n - i] / (n - i) for i in range(5) if n > i)
    return out, g[n] if 0 <= n <= 4 else 0


def ss(n):
    return (F(3, 2 * n + 5) - F(1, 2 * n + 7)) / 12 - (F(6, n + 3) - F(6, n + 4) + F(11, n + 5)) / 30


def sieve(H):
    x = sym.symbols("x")
    disc = sym.factor(sum(c / (x - i) for i, c in enumerate(g)))
    assert (
        sym.cancel(
            disc * prod(x - j for j in range(5)) + 8 * (x**4 + 6 * x**3 + 23 * x**2 + 42 * x + 24)
        )
        == 0
    )
    hits = {}
    for n in range(5, 2048):
        multiple = (
            -1440
            * (2 * n + 5)
            * (2 * n + 7)
            * prod(range(n + 1, n + 6))
            * (n**4 + 6 * n**3 + 23 * n**2 + 42 * n + 24)
        )
        if multiple % H[n].denominator == 0:
            v = -mixed(n, H)[0] / ss(n)
            assert v.denominator > 1
            hits[str(n)] = str(v)
    assert list(map(int, hits)) == list(range(5, 11))
    return hits


def q(v):
    return Q(v.numerator, v.denominator)


def fraction(v):
    return F(int(v.numerator), int(v.denominator))


def kernel(j, N):
    # K=2/(1+sqrt(1-s)). Coefficients of K^j and K^j log((1+sqrt(1-s))/2).
    p = [Q(1)]
    der = [Q(0)]
    for i in range(1, N):
        c = Q(j * comb(2 * i + j, i), (2 * i + j) * 4**i)
        p.append(c)
        der.append(-c * (Q(1, j) + sum(Q(1, k + j) for k in range(i + 1, 2 * i))))
    return Poly(p), Poly(der)


def SS_integral(N):
    """Return rational SS entries through s**(N-1) for s=z(1-h^2)."""
    R, H, L = sym.symbols("R H L")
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

    @lru_cache(None)
    def rp(p):
        # R^p=(1-s)^(p/2).
        w = [Q(1)]
        for k in range(1, N):
            w.append(w[-1] * Q(2 * (k - 1) - p, 2 * k))
        return Poly(w)

    # H=h^2. G multiplies Lambda, B is the constant part, C is d_nu G.
    A = [Poly([]), Poly([])]
    B = [Poly([]), Poly([])]
    C = [Poly([]), Poly([])]
    for j in range(2, 7):
        form = sym.expand(I[j - 2] + (3 * H / R**2 - 1) * D[j - 2] / (32 * R**3))
        K, Klog = kernel(j, N)
        for power in (0, 1):
            for order in (0, 1):
                terms = form.coeff(H, power).coeff(L, order)
                coeff = Poly([])
                for term in sym.Add.make_args(terms):
                    c, p = term.as_coeff_exponent(R)
                    assert c.is_Rational and p.is_Integer
                    coeff += Q(int(c.p), int(c.q)) * rp(int(p))
                basic = coeff * K * Q(1, j)
                if order == 1:
                    A[power] += basic
                    B[power] += 2 * coeff * Klog * Q(1, j)
                    C[power] += basic * Q(-5 * j - 6, 3 * j) - 2 * coeff * Klog * Q(1, j)
                else:
                    B[power] += basic

    harmon = harmonics(2 * N + 6)
    out = []
    for m in range(N):
        g0 = g1 = g2 = F(0)
        for P in (0, 1):
            M = m + 1
            moment = F(1, 2 * P + 1)
            for k in range(1, M + 1):
                moment *= F(2 * k, 2 * P + 2 * k + 1)
            ell = harmon[M] - 2 * harmon[2 * (P + M + 1)] + harmon[P + M + 1]
            val = fraction(A[P][m])
            const = fraction(B[P][m]) - ell * val
            deriv = fraction(C[P][m]) + ell * val
            g0 += moment * const / 12
            g1 -= moment * val / 12
            g2 += moment * (const - deriv) / 9
        assert g1 == ss(m - 1)
        out.append((g0, g1, g2))
    assert [x[0] for x in out[:3]] == [F(14, 225), F(13211, 441000), F(406201, 23814000)][:N]
    assert [x[2] for x in out[:3]] == [F(1183, 2700), F(101833, 330750), F(2076709, 8930250)][:N]
    return out


def table(base=RESULTS):
    ref = ROOT / "evidence" / "v20ffcol.json"
    sha = hashlib.sha256(ref.read_bytes()).hexdigest()
    assert sha == "dc82fad082392043675dd9c2a86691a7f602f128ccce271a7c649afa47f52c83"
    rows = json.loads(ref.read_text(encoding="utf-8"))["coefficients"]
    H = harmonics(2047)
    roots = sieve(H)
    secondary = SS_integral(322)
    report = {}
    pi = sym.pi
    z3 = sym.zeta(3)
    for n in range(-1, 321):
        P, Y = mixed(n, H)
        a0, S, a1 = secondary[n + 1]
        C2 = F(2, 3) * (P + 2 * S + Y * sym.zeta(2))
        assert sym.expand(C2 - sym.sympify(rows[str(n)][2])) == 0, n
        LL = sym.expand(F(4, 9) * (P + 3 * S + Y * sym.zeta(2)))
        NLL = sym.expand(sym.sympify(rows[str(n)][1]) + a1 - F(4, 3) * a0)
        if n < 2:
            assert (
                sym.expand(
                    LL
                    - [
                        sym.Rational(13, 90),
                        F(85847, 14175) - 16 * pi**2 / 27,
                        -F(440999, 4725) + 256 * pi**2 / 27,
                    ][n + 1]
                )
                == 0
            )
            assert (
                sym.expand(
                    NLL
                    - [
                        -F(659, 225),
                        -F(42594499, 992250) - 104 * pi**2 / 27 + 64 * z3,
                        F(5211309829, 5953500) + 320 * pi**2 / 9 - 1024 * z3,
                    ][n + 1]
                )
                == 0
            )
            print(n, LL, NLL)
        report[str(n)] = dict(
            P_rational=str(P),
            P_zeta2=Y,
            S=str(S),
            SS_10=str(a0),
            SS_21=str(a1),
            L3=str(LL),
            L2=str(NLL),
        )
    assert len(report) == 322
    save_result(
        "highest_flavour.json",
        dict(
            convention="[a^4 C_F (T_F n_f)^3] Born-normalized dz spectrum",
            NNLO_SHA256=sha,
            NNLO_LL_matches=len(report),
            SS_log_matches=len(report),
            noninteger_roots=roots,
            coefficients=report,
        ),
        base,
    )
    print(len(report), "NNLO and SS comparisons passed; roots", roots)
    return report


if __name__ == "__main__":
    table()
