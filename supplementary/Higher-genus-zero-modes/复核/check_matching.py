"""Exact cross-checks in H*(X^n,Q), with the graded tensor signs included."""
from collections import defaultdict
from fractions import Fraction as F
from math import comb, factorial
from functools import lru_cache

# slot codes 0, +a, -a, P are 1, alpha_a, beta_a, [point]
P = 999


def scale(a, k):
    return {m: c*k for m, c in a.items() if c*k}


def add(*a):
    z = defaultdict(int)
    for h in a:
        for m, v in h.items():
            z[m] += v
    return {m: v for m, v in z.items() if v}


def prod(a, b):
    z = defaultdict(int)
    for m, u in a.items():
        for n, v in b.items():
            h = []
            sign = 1
            carry = 0
            for i, j in zip(m, n):
                if i not in (0, P) and carry:
                    sign = -sign
                if j not in (0, P):
                    carry ^= 1
                if i == 0 or j == 0:
                    h.append(i or j)
                elif i == -j:
                    h.append(P)
                    if i < 0:
                        sign = -sign
                else:
                    break
            else:
                z[tuple(h)] += u*v*sign
    return {m: v for m, v in z.items() if v}


def check(g, s):
    count = 2*s
    one = {(0,)*count: 1}

    def slot(i, x):
        v = [0]*count
        v[i] = x
        return {tuple(v): 1}

    def powers(a, n):
        out = [one]
        for _ in range(n):
            out.append(prod(out[-1], a))
        return out

    pts = [slot(i, P) for i in range(count)]
    eta = add(*pts)

    def forms(c):
        return add(*(slot(i, c) for i in range(count)))

    om = add(*(prod(forms(c), forms(-c)) for c in range(1, g+1)))

    @lru_cache(None)
    def diag(i, j):
        terms = [pts[i], pts[j]]
        for c in range(1, g+1):
            terms += [prod(slot(i, -c), slot(j, c)),
                      scale(prod(slot(i, c), slot(j, -c)), -1)]
        return add(*terms)

    @lru_cache(None)
    def match(rest):
        if not rest:
            return one
        return add(*(prod(diag(rest[0], rest[j]),
                          match(rest[1:j] + rest[j+1:]))
                     for j in range(1, len(rest))))

    m = match(tuple(range(count)))
    eta_p = powers(eta, count)
    om_p = powers(om, min(g, s))

    other = add(*(scale(prod(om_p[k], eta_p[s-k]),
                        F((-1)**k * sum(comb(g-k, j) for j in range(s-k+1)),
                          factorial(k)))
                  for k in range(min(g, s)+1)))
    assert m == other
    pairing = prod(m, eta_p[s]).get((P,)*count, 0)
    assert pairing == factorial(2*s)
    assert add(*(diag(i, j) for i in range(count) for j in range(i+1, count))) == add(scale(eta, count+g-1), scale(om, -1))
    print("genus", g, "pairs", s, "terms", len(m), "pairing", pairing)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Run without -O")
    for s in (1, 2, 3):
        for g in range(1, 4):
            check(g, s)
    print("PASS")
