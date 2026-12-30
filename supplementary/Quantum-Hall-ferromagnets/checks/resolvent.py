"""Exact finite checks for paper 04, the filling-one Coulomb ferromagnet.

Run with Python 3.10+ (standard library only). At flux m on the sphere,
X = -Delta/m has eigenvalues x_l = l(l+1)/m. Test (3.6) on each harmonic,
compare (3.8) with coherent-state weights, and check the nonconstant-mode
bound used in the lower estimate of (5.2). No saved tables are needed.
These finite checks do not prove the many-body inequalities or their limits.
"""

from fractions import Fraction as F
from math import factorial


FLUXES = (*range(1, 12), 13, 17, 20, 24, 31)


def check(ok, *detail):
    if not ok:
        raise ArithmeticError(*detail)


def check_resolvent(m, s, c, x, p):
    # Solve (3.5) backwards, normalizing at the left boundary.
    v = {m: F(0), m - 1: F(1)}
    for i in reversed(range(m)):
        v[i - 1] = (2 + s / c[i]) * v[i] - v[i + 1]
    v = {i: value / v[-1] for i, value in v.items()}
    a = [v[i] ** 2 / c[i] for i in range(m)] + [F(0)]
    diagonal = [v[i] * (v[i - 1] - v[i + 1]) / c[i] for i in range(m)]
    adjacent = [a[i] - a[i + 1] for i in range(m)]
    check(min(diagonal) > 0 and min(adjacent) > 0, "coefficients", m, s)

    for ell, eigenvalue in enumerate(x):
        # Forward recurrence (3.4) with T_0 = 1. Only l = 0 has T_m != 0.
        t = {-1: F(0), 0: F(1)}
        for i in range(m):
            t[i + 1] = (2 - eigenvalue / c[i]) * t[i] - t[i - 1]
        check(t[m] == (m + 1 if ell == 0 else 0), "endpoint", m, ell)
        rhs = (v[m - 1] * t[m]) ** 2 / (eigenvalue + s)
        rhs += sum(diagonal[i] * t[i] ** 2 + adjacent[i] * t[i] * t[i + 1]
                   for i in range(m))
        check(rhs == 1 / (eigenvalue + s), "(3.6)", m, s, ell)

    spectral = sum(w * z / (z + s) for w, z in zip(p, x))
    check(v[0] == spectral, "(3.8)", m, s)
    # Section 5.2 removes l = 0 before estimating the Taylor remainder.
    moment = sum(p[ell] / (x[ell] + s) ** 2 for ell in range(1, m + 1))
    check(moment <= m / ((m + 1) * s), "(5.2) spectral bound", m, s)


def run():
    modes = parameters = 0
    for m in FLUXES:
        c = [F((i + 1) * (m - i), m) for i in range(m)]
        x = [F(ell * (ell + 1), m) for ell in range(m + 1)]
        # Rodrigues' formula for the harmonic weights of the coherent projector.
        p = [F((2 * ell + 1) * factorial(m) ** 2,
               factorial(m - ell) * factorial(m + ell + 1)) for ell in range(m + 1)]
        check(sum(p) == 1 and p[0] == F(1, m + 1), "normalization", m)
        check(sum(w * z for w, z in zip(p, x)) == 1, "first moment", m)
        beta = F(2 * 4**m * factorial(m) ** 2, factorial(2 * m + 1))
        check(sum(p[l] * x[l] / (2 * l + 1) for l in range(m + 1)) == beta / 4,
              "Coulomb coefficient", m)
        for s in (F(1, 4 * m), F(1, 3), F(3), F(43, 10), F(1, 100000), F(10000)):
            check_resolvent(m, s, c, x, p)
            modes += m + 1
            parameters += 1
    print(f"Verified (3.6) for {modes} harmonics, including {parameters} constant modes.")
    print(f"Verified (3.8) and the spectral bound for (5.2) at {parameters} pairs (m, s).")


if __name__ == "__main__":
    run()
