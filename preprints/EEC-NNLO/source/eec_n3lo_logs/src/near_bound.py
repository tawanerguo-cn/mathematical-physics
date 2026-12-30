"""Exact local checks for section 75. Run python -B src/near_bound.py."""
from itertools import product
from math import factorial
import sympy as sp


def color():
    # A traceless matrix basis with its trace-dual. Each paired index
    # contracts as sum_a t^a tensor t^a with tr(t^a t^b) = delta_ab/2.
    left, dual = [], []
    for i, j in product(range(3), repeat=2):
        if i == j:
            continue
        m = sp.zeros(3)
        m[i, j] = 1
        left.append(m)
        dual.append(m.T / 2)
    for m in [sp.diag(1, -1, 0), sp.diag(1, 1, -2)]:
        left.append(m)
        dual.append(m / (2 * sp.trace(m * m)))
    comm = {(i, j): x * y - y * x for i, x in enumerate(dual)
            for j, y in enumerate(dual)}
    out = 0
    for i, j, k, l in product(range(8), repeat=4):
        ff = -2 * sp.trace(comm[i, j] * comm[k, l])
        if not ff:
            continue
        a, p, b, d = (left[r] for r in (i, j, k, l))
        for m, v in zip(left, dual):
            x, y = a * m * b, p * (d * v - v * d)
            out -= ff * (sp.trace(x * y) - sp.trace(x) * sp.trace(y) / 3) / 2
    assert out == -sp.Rational(3, 4)
    return out


def soft():
    a, c, T, x, y, f = sp.symbols("a c T x y f")
    gram = sp.Matrix([[0, T, a], [T, 0, c], [a, c, 0]]) / 2
    A, B, n = [sp.eye(3)[:, i] for i in range(3)]

    def dot(v, w):
        return (v.T * gram * w)[0]

    def vertex(v, w, p, q):
        # Two incoming momenta p,q. The third momentum is -p-q.
        return dot(v, w) * (p - q) + dot(v, p + 2*q)*w - dot(w, 2*p + q)*v

    ka, kb, p = x*A/a, y*B/c, f*n
    W = vertex(A, n, ka, p)
    S = vertex(B, n, kb, -ka - kb - p)
    poly = sp.Poly(sp.expand(dot(W, S)), x, y, f)
    assert sp.expand(poly.as_expr() - T*(x*x - x*y)/8
                     - a*c*f*(3*x+y)/8) == 0
    ans = [sp.S.Zero, sp.S.Zero]
    for (i, j, m), coef in poly.terms():
        assert i+j+m == 2 and i+m > 0
        beta = sp.Rational(factorial(i+m-1)*factorial(j+m),
                           factorial(i+j+2*m))
        ans[m] += coef*(-1)**(m+1)*(T/(a*c))**m*beta
    assert ans == [0, 5*T/48]
    return poly.as_expr(), ans


def spin():
    # Gamma traces in the quotient w^2 = 0. The two insertions Z stand for
    # the contracted indices of the vector current. Pair them only at the end.
    s, t, a, c, T = sp.symbols("s t alpha beta T")
    inv = {("A", "B"): T, ("A", "H"): s, ("B", "H"): t,
           ("A", "Q"): a, ("B", "Q"): c, ("H", "Q"): 0}
    z = {i: sp.Symbol("z"+i) for i in "ABHQ"}
    zz = sp.Symbol("zz")

    def dot(i, j):
        if i == j:
            return zz if i == "Z" else sp.S.Zero
        if "Z" in (i, j):
            return z[j if i == "Z" else i]
        return sp.sympify(inv[tuple(sorted((i, j)))]) / 2

    def trace(word):
        if not word:
            return 4
        return sum((-1)**(j+1)*dot(word[0], word[j])
                   * trace(word[1:j]+word[j+1:]) for j in range(1, len(word)))

    def contract(word):
        f = sp.expand(trace(word)).subs(zz, 4)
        for i, j in product(z, repeat=2):
            f = f.subs(z[i]*z[j], dot(i, j))
        assert not (set(z.values()) & f.free_symbols)
        return -f

    terms = [(1/s, "QAZ"), (1/s, "QHZ"), (-1/t, "ZBQ"), (-1/t, "ZHQ")]
    value = sum(x*y*contract("A"+v+"B"+w[::-1])
                for (x, v), (y, w) in product(terms, repeat=2))
    target = 4*(T+s+t)*(a/s-c/t)**2
    assert sp.cancel(value-target) == 0
    return target


def harmonic():
    b, u = sp.symbols("b u")
    # Separate the three possible angular factors from the common poles.
    ratios = [1, (1+10*b)/(1+8*b), (1+7*b)/(1+9*b)]
    mat = sp.Matrix([[sp.series(R, b, 0, 3).coeff(b, k)
                      for R in ratios] for k in range(3)])
    assert mat.det() == 4
    value = (u+10) / ((u+5)*(u+6)*(u+7)*(u+8))
    assert value.subs(u, -2) == sp.Rational(1, 45)
    assert value.subs(u, 0) == sp.Rational(1, 168)
    return mat.det(), value.subs(u, -2), value.subs(u, 0)


if __name__ == "__main__":
    print("color", color())
    print("spin", spin())
    print("soft", soft())
    print("determinant, special, ordinary", harmonic())

