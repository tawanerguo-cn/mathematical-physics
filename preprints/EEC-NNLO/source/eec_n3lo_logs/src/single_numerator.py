"""Exact checks of the double-soft pole count and the four simple moving nodes."""

import argparse
from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import factorial, prod
from pathlib import Path

from common import RESULTS, save_result

NODES = (8, 9, 10, 11)


def bary_weight(m, nodes=NODES):
    return Fraction(1, prod(m - j for j in nodes if j != m))


def gamma_degree(k):
    """Pole of Gamma(k + eps*t) for generic t."""
    return int(k <= 0)


def gamma_test(limit=9):
    seen = Counter()
    for N, a in product(range(-limit, limit + 1), range(limit + 1)):
        gamma1 = sum(map(gamma_degree, (a, 1 + N, -N)))
        gamma1 -= sum(map(gamma_degree, (-N, 1 + N + a)))
        assert gamma1 == (a == 0) + (N <= -1) - (N + a <= -1)
        assert gamma1 <= 1
        seen[f"C{gamma1}"] += 1
    for z0, j, d in product(range(-2 * limit, 2 * limit + 1), range(limit + 1), range(limit + 1)):
        gamma2 = sum(map(gamma_degree, (1 + z0 + d, 1 + j, -1 - j - z0)))
        gamma2 -= sum(map(gamma_degree, (-z0, 2 + j + z0 + d)))
        assert gamma2 == (z0 + d <= -1) + (j + z0 >= -1) - (z0 >= 0) - (j + z0 + d <= -2)
        assert gamma2 <= 2
        assert (gamma2 == 2) == (-1 - j <= z0 <= -1 - d)
        seen[f"D{gamma2}"] += 1
    return dict(sorted(seen.items()))


def expand_at_nodes(degree):
    """Barycentric interpolation of x**degree with the four nodes at m*b."""
    c = [Fraction(0) for _ in NODES]  # ascending powers of x, b omitted by homogeneity
    for m in NODES:
        p = [m**degree * bary_weight(m)]
        for r in NODES:
            if r == m:
                continue
            p = [-r * x + y for x, y in zip(p + [0], [0] + p)]
        c = [x + y for x, y in zip(c, p)]
    assert c == [int(i == degree) for i in range(4)]
    return c


def rank(rows):
    a = [list(map(Fraction, row)) for row in rows]
    pivot = 0
    for col in range(len(a[0])):
        idx = next((i for i in range(pivot, len(a)) if a[i][col]), None)
        if idx is None:
            continue
        a[idx], a[pivot] = a[pivot], a[idx]
        x = a[pivot][col]
        a[pivot] = [y / x for y in a[pivot]]
        for i in range(pivot + 1, len(a)):
            x = a[i][col]
            if x:
                a[i] = [y - x * z for y, z in zip(a[i], a[pivot])]
        pivot += 1
    return pivot


def test_nodes(points, degree):
    # Homogeneous degree in (x,b,zeta_1,zeta_2), set b=1 afterwards.
    # Return True exactly when vanishing on these directions forces [x**degree]=0.
    powers = [(i, j, k) for i in range(degree + 1) for j in range(degree + 1 - i)
              for k in range(degree + 1 - i - j)]
    rows = [[m**i * u**j * v**k for i, j, k in powers] for m, u, v in points]
    row = [int(i == degree) for i, j, k in powers]
    return rank(rows + [row]) == rank(rows) if rows else False


def compute():
    rows = []
    for degree in range(4):
        expand_at_nodes(degree)
        # q-th moments computed without expanding the rational fraction.
        for q in range(4):
            c = sum(bary_weight(m) * m ** (degree + q) for m in NODES)
            if degree + q <= 3:
                assert c == (degree + q == 3)
        for size in range(1, 5):
            for subset in combinations(NODES, size):
                for u, v in [(0, 0), (-2, -2), (-2, 5)]:
                    assert test_nodes([(m, u, v) for m in subset], degree) == (size > degree)
        q = 3 - degree
        rows.append(dict(x=degree, log=6 + q, per_slot_scale=str(Fraction(1, factorial(6 + q)))))
    ordinary = {str(m):int(1 / bary_weight(m)) * prod(m - r for r in range(1, 7)) for m in NODES}
    assert list(ordinary.values()) == [-30240, 40320, -120960, 907200]
    assert not test_nodes([(9, -2, 0), (11, -4, 0)], 1)
    # A version of the example in section 102, with irrelevant analytic units stripped.
    # Its two residues B9, B11 are -(z+2b)/(2b), (z+4b)/(2b).
    for b, z in product((1, 3, -5), (-8, -3, 0, 7)):
        y9, y11 = Fraction(-z-2*b, 2*b), Fraction(z+4*b, 2*b)
        for x in (-17, 0, 9, 22):
            n = (x-8*b)*(x-10*b)*(y9*(x-11*b) + y11*(x-9*b))
            assert n == (x-8*b)*(x-10*b)*(x+z-7*b)
    return dict(nodes=NODES, ordinary_node_factor=ordinary, polynomials=rows,
                directions_checked=4 * 15 * 3, different_directions_example="x + zeta - 7*b",
                gamma_orders=gamma_test())


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, default=RESULTS)
    report = compute()
    save_result("single_numerator.json", report, ap.parse_args().out)
    print(report)
