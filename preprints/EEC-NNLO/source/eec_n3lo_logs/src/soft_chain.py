"""Finite tests for the two near kernels (123--124) and the hard insertion (133).

The exact geometry uses fractions. No truncated energy integral is used to infer
the pole order of a dimensionally regulated graph.
"""

import argparse
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from random import Random

from mpmath import mp
from common import RESULTS, digest, read_result, save_result
from single_shapes import unpack

NAME = "soft_chain.json"


def shapes(base):
    data = read_result("single_shapes.json.gz", base)["by_id"]["40"]
    labels = {3: "sh", 66: "sj", 129: "kh", 192: "kj", 130: "sk", 131: "skh", 194: "skj"}

    def signature(tree):
        return "+".join(labels[m] for m in sorted(tree) if m in labels) or "_"

    hist = Counter(
        tuple(sorted([signature(left), signature(right)]))
        for code in data["fibres"]
        for left, right, _ in unpack(code, data["shares"])
    )
    c0 = {("_", "sj+skj"): 37260, ("_", "kj+skj"): 37260}
    c1 = {("_", "sk+skj"): 75060, ("kj", "sk"): 71010}
    assert all(hist[k] == v for k, v in {**c0, **c1}.items())
    singles = {k: v for k, v in hist.items() if k not in c0 and k not in c1}
    assert len(singles) == 10 and set(singles.values()) == {6750}
    assert hist.total() == 288090
    return {
        "C0": sum(c0.values()),
        "C1": sum(c1.values()),
        "one": sum(singles.values()),
        "by_clusters": [[*k, v] for k, v in sorted(hist.items())],
    }


def add(a, b):
    return tuple(x + y for x, y in zip(a, b, strict=True))


def scale(t, a):
    return tuple(t * x for x in a)


def sub(a, b):
    return add(a, scale(-1, b))


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def sq(a):
    return dot(a, a)


def geometry():
    rnd = Random(124133)
    e = (Q(3, 5), Q(4, 5))

    def positive():
        return Q(rnd.randrange(1, 22), rnd.randrange(3, 12))

    def vec():
        return tuple(positive() - positive() for _ in range(2))

    count = Counter()
    examples = []
    # r=epsilon^2 makes the four-vector checks exactly rational.
    for tau, rho in product([-1, 1], repeat=2):
        while count[tau, rho] < 60:
            w, l, v = vec(), vec(), vec()
            J, f, g, nu, u = (positive() for _ in range(5))
            eps = positive() / 100
            r = eps**2
            F, U = tau * f, rho * g
            A = sq(sub(w, e))
            C = 1 + r * (F + U) / J
            if not A or not U + F or C <= 0:
                continue

            def hard(x):
                return (J, r * J * sq(w) + r * r * x / J, *scale(eps * J, w))

            def soft(y, z, beta):
                return (r * y, r * r * z, *scale(r * eps, beta))

            def virtuality(*args):
                q = [sum(p) for p in zip(*args, strict=True)]
                return (q[0] * q[1] - sq(q[2:])) / r**2

            p = soft(F, F, scale(F, e))
            k = soft(U, nu, l)
            K = U * nu - sq(l)
            T = J * (nu - 2 * dot(w, l) + U * sq(w))
            B = nu - 2 * dot(e, l) + U
            a = J * A
            delta = F * (a + r * B)
            D = T + F * a + r * K + r * F * B
            xstar = -D / C
            Ds = lambda x: (1 + r * F / J) * x + F * a
            Dk = lambda x: (1 + r * U / J) * x + T + r * K
            if not all((D, delta, Ds(xstar), Dk(0), Dk(xstar))):
                continue
            assert virtuality(p) == 0 and virtuality(k) == r * K
            assert virtuality(k, p) == r * (K + F * B)
            for x in (u, 0, xstar):
                q = hard(x)
                assert virtuality(q) == x and virtuality(q, p) == Ds(x)
                assert virtuality(q, k) == Dk(x) and virtuality(q, k, p) == C * x + D
            # The remainders on changing the representative have lost D.
            assert (1 / Ds(xstar) - 1 / (F * a)) / D == (1 + r * F / J) / C / (F * a * Ds(xstar))
            assert (1 / Dk(0) + 1 / delta) / D == 1 / (delta * Dk(0))
            assert (1 / Dk(xstar) + 1 / delta) / D == (1 - (1 + r * U / J) / C) / (delta * Dk(xstar))
            kl = soft(U, U * sq(v), scale(U, v))
            y = sub(v, e)
            d = sub(w, e)
            on = virtuality(hard(0), kl, p)
            assert virtuality(kl) == 0 and virtuality(kl, p) == r * F * U * sq(y)
            assert on == U * J * (sq(sub(y, d)) + F / U * A + r * F / J * sq(y))
            centre = scale(1 / (J + r * F), add(scale(J, w), scale(r * F, e)))
            mass = F / U * A * J * (J + r * (F + U)) / (J + r * F) ** 2
            assert on == U * (J + r * F) * (sq(sub(v, centre)) + mass)
            t = -rho
            assert (tau == t and tau * U < 0) or (tau != t and tau * U > 0)
            assert tau != t or -tau / U == 1 / g
            if not count[tau, rho]:
                examples.append([tau, rho, *map(str, (r, F, U, J, A, xstar, on, mass))])
            count[tau, rho] += 1
    return {
        "signed_samples": [[*k, v] for k, v in sorted(count.items())],
        "columns": "tau rho r F U J A xstar on_shell_D mass".split(),
        "examples": examples,
    }


def close(x, y, tol="1e-20"):
    assert abs(x - y) < mp.mpf(tol) * max(1, abs(y)), (x, y, abs(x - y))


def angular(a, b, z):
    """Continuation of (124.6) for unit d and Y_a(d)=1."""
    c = 1 + z
    return mp.gamma(1 - b) * c ** (b - 1) * mp.hyp2f1(1 - b, a + b, 1 + a + b, 1 / c) / (a + b)


def massive():
    # Test the single denominator on a converging strip.
    h = mp.mpf(2) / 3
    masses = [mp.mpf(3) / 7, mp.mpc(2, 3) / 4, mp.mpc(-2, -3) / 5]
    for z in masses:
        # t=x^3 in the radial beta integral gives a regular lower end.
        direct = mp.quad(lambda x: 3 * x / (x**3 + z), [0, 1, mp.inf]) / mp.gamma(h)
        close(direct, mp.gamma(1 - h) * z ** (h - 1))
    # Three Euclidean dimensions. Perform the polar cosine integral first,
    # including for the vector projection, and invert the large-radius tail.
    for z in masses:
        for a in (0, 1):

            def radius(r):
                m = r * r + 1 + z
                t = 2 * r / m
                if abs(t) < mp.mpf("1e-10"):
                    y = t * t / 3 + t**4 / 5 + t**6 / 7
                else:
                    y = mp.atanh(t) / t - 1
                return 2 / mp.sqrt(mp.pi) * (y if a else 2 * (1 + y) / m)

            direct = mp.quad(lambda r: radius(r) + radius(1 / r) / r**2, [0, mp.mpf(1) / 2, 1])
            close(direct, angular(a, mp.mpf("0.5"), z))
    return {"one_denominator": len(masses), "polar_three_dimensional": 2 * len(masses)}


def negative():
    # Split the real interval at the root and give the two sides their
    # boundary phases. Compare to a single complex continuation off the cut.
    total = 0
    b = mp.mpf(2) / 5
    for a, rho, z in product((0, 1, 3), [-1, 1], [-mp.mpf(2) / 5, -mp.mpf(7) / 4]):
        c = 1 + z
        phase = mp.expjpi(rho * (b - 1))
        if c > 0:
            lo = c ** (a + 2 * b - 1) * mp.beta(a + b, b)
            hi = mp.quad(lambda t: 5 * (1 - c) ** b * t * (c + (1 - c) * t**5) ** (a + b - 1), [0, 1])
        else:
            lo = 0
            hi = mp.quad(lambda t: 5 * t ** (5 * a + 1) * (t**5 - c) ** (b - 1), [0, 1])
        direct = mp.gamma(1 - b) * (lo + phase * hi)
        close(direct, angular(a, b, z + rho * mp.j * mp.mpf("1e-36")))
        total += 1
    phases = 0
    for rho, tau, g0, f0, v0 in product([-1, 1], [-1, 1], [2, 5], [1, 4], [1, 3, 6]):
        g, f, v = mp.mpf(g0), mp.mpf(f0), mp.mpf(v0) / 7
        z = 1 - v + tau * f / (rho * g)
        if abs(z) < mp.mpf("1e-20"):
            continue
        for k in range(4):

            def boundary(x, sign):
                return abs(x) ** (b - 1 - k) * (1 if x > 0 else mp.expjpi(sign * (b - 1 - k)))

            # Both sides after k derivatives in F, stripped of the same falling factorial.
            lhs = boundary(z, rho) / (rho * g) ** k
            rhs = (
                rho
                * mp.expjpi(b * (rho - 1) / 2)
                * g ** (1 - b)
                * boundary(tau * f + (1 - v) * rho * g, 1)
            )
            close(lhs, rhs)
            phases += 1
    return {"boundary_hypergeometric": total, "phase_and_derivatives": phases}


def mellin_barnes():
    count = 0
    for a, b, z in [(0, mp.mpf("0.4"), mp.mpf("0.45")), (2, mp.mpf("0.53"), mp.mpf("2.2"))]:
        assert b - 1 < mp.mpf("-0.25") < 0

        def integrand(y):
            x = mp.mpc("-0.25", y)
            kernel = (
                mp.gamma(a + b)
                * mp.gamma(-x)
                * mp.gamma(b - x)
                * mp.gamma(1 + x - b)
                / mp.gamma(a + 2 * b - x)
            )
            return mp.re(z**x * kernel)

        direct = mp.quad(integrand, [0, 1, 4, 12, 28]) / mp.pi
        close(direct, angular(a, b, z))
        count += 1
    return count


def hard_factor(a, b, beta):
    return (
        mp.gamma(beta)
        * mp.gamma(b + a)
        * mp.gamma(b + beta)
        * mp.gamma(1 - b - beta)
        / mp.gamma(2 * b + beta + a)
    )


def hard():
    b, beta = mp.mpf("0.4"), mp.mpf("0.2")
    # Full f/g axis in the actual strip, using (124.6) first.
    for a in (0, 1, 2):

        def integral(x):
            return 5 * (angular(a, b, x**5) + x ** (-2) * angular(a, b, x ** (-5)))

        direct = mp.quad(integral, [0, mp.mpf("0.5"), 1])
        close(direct, hard_factor(a, b, beta))
    shifted, phases = 0, 0
    b = mp.mpf("1e-16")
    for tau, j, u in product([-1, 1], range(9), [-2, 0, 1, 2]):
        lam = (2 + u) * b
        beta = 2 + lam + j
        for rho in (-1, 1):
            pref = tau**j * mp.expjpi(-(rho - tau) * beta / 2)
            close(pref, rho**j * mp.expjpi(-(rho - tau) * lam / 2))
            phases += 1
        q = hard_factor(0, b, beta)
        close(q * b * (lam + b), (-1) ** j, "1e-13")
        # After fixing an orientation, multiplying by the W sum and
        # stripping the kinematic sign (-1)^j and the phase -i*pi.
        common = q * (-1) ** j * mp.expjpi(-(1 - tau) * lam / 2)
        peak = common * (1 - mp.expjpi(2 * (lam + b))) / (-mp.j * mp.pi)
        close(b * peak, 2, "1e-13")
        shifted += 1
    return {
        "energy_ratio_integrals": 3,
        "signed_shifts": phases,
        "leading_residues": shifted,
        "leading_tolerance": "1e-13",
        "test_b": "1e-16",
    }


def compute(base=RESULTS):
    with mp.workdps(48):
        return {
            "catalogue": shapes(base),
            "shells": geometry(),
            "angular": massive(),
            "crossing": negative(),
            "mellin_barnes": mellin_barnes(),
            "hard": hard(),
            "quadrature_tolerance": "1e-20",
        }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base", type=Path, default=RESULTS)
    parser.add_argument("--out", type=Path, default=RESULTS)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    data = compute(args.base)
    if args.check:
        assert digest(data) == digest(read_result(NAME, args.out))
    else:
        save_result(NAME, data, args.out)
    print(data["catalogue"], data["hard"], digest(data))
