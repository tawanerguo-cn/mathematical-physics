"""Exact scalar tail and gap check for the closed-surface theorem.

Uses the pair test in Seidel and Tang v0.2, sheet 8, and only the standard
library. The large positivity checks are separate (see ../公开证书).
"""
from fractions import Fraction as Q
from math import comb, factorial
from decimal import Decimal, getcontext
import json
from pathlib import Path
from zipfile import ZipFile

getcontext().prec = 32


def show(x):
    return str(Decimal(x.numerator) / Decimal(x.denominator))


def check():
    archive = Path(__file__).resolve().parents[1] / "公开证书" / "Seidel-Tang-v0.2.zip"
    with ZipFile(archive) as source:
        root = source.namelist()[0] + 'planar/'
        optimal = json.loads(source.read(root + 'optimal-m3.json'))
        ledger = json.loads(source.read(root + 'ledger13.json'))
    price = Q(4, 3) * sum(map(Q, optimal['h']))
    initial = Q(17733, 10**6) - Q(sum(ledger['D']), 10**15)
    assert initial == Q('0.022120982106328')
    assert price < Q('0.000147002783')
    # e^77 upper bound from the ratio test.
    exp_upper = sum(Q(77**k, factorial(k)) for k in range(201))
    exp_upper += 2 * Q(77**201, factorial(201))
    costs = {1: {}, 3: {}}
    for n in range(77, 121):
        u = Q(-2, 3) ** (n - 3)
        k = comb(n-1, 2)
        x = Q(16 - 40*(n-1) + 25*k, 36) * u
        y = Q(3, 4) * u
        off2 = Q(25*k, 48) * u**2
        X = x if x > 0 else n * abs(u)
        Y = max(y, off2 / X)
        assert X > 0 and Y >= 0 and X*Y >= off2
        assert X >= x and Y >= y
        for j, penalty in [(1, X - x), (3, Y - y)]:
            pi_lower = Q(77**(n-j), factorial(n-j)) / exp_upper
            costs[j][n] = Q(5, 3) * penalty / pi_lower
    first = Q(32 * 34**3, 3**34) / (1-Q(35**3, 3*34**3))
    last = Q(5*121**2*122**2, 24) * Q(2, 3)**118 / (1-Q(2, 3)*Q(122, 121)**4)
    tail = first + last
    for j, c in [(1, 1), (3, 2)]:
        n = max(costs[j], key=costs[j].get)
        print(f"j={j} worst n={n} price={show(costs[j][n])} multiplicity={c}")
        tail += c * costs[j][n]
    lower = initial - price - tail
    print(f"C={show(price)} total tail={show(tail)}")
    print(f"lower={show(lower)}")
    assert tail < Q('0.000000004827743')
    assert lower > Q('0.021973974496234')
    print("PASS")


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Re-run without -O")
    check()
