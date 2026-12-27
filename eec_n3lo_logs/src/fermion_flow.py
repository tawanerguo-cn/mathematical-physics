"""Exact colour and leading tensor checks for the labelled flow in section 28b.

The object checked is the homogeneous integral, not a sum over all QCD cuts.
"""

import argparse
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import product
from math import factorial
from pathlib import Path

import sympy as sp

from common import RESULTS, save_result


FLOW = "LNHPJRGVSXZF"
EDGES = "LN NH HP HQ NS LF RJ RG GV VW GX XZ PW QZ FW FZ SV SX PJ QJ".split()
TRIPLES = (("HQ", "QJ", "QZ"), ("VW", "FW", "PW"))


def colour():
    """Expand two commutators and apply the fundamental Fierz identity eight times."""
    path = {frozenset((v, u)) for v, u in zip(FLOW, FLOW[1:] + FLOW[:1])}
    gluons = [e for e in EDGES if frozenset(e) not in path]
    trace = [next(e for e in gluons if v in e) for v in FLOW if v not in "LR"]
    assert len(path) == 12 and len(gluons) == 8
    assert all({e for e in gluons if n in e} == set(t) for n, t in zip("QW", TRIPLES))
    nc = sp.Symbol("Nc")
    terms = Counter()
    for i, j in product(range(2), repeat=2):
        occ = defaultdict(list)
        size = 0
        for word in (trace, TRIPLES[0][:: 1 - 2 * i], TRIPLES[1][:: 1 - 2 * j]):
            for n, c in enumerate(word):
                occ[c].append((size + n, size + (n + 1) % len(word)))
            size += len(word)
        assert all(len(occ[e]) == 2 for e in gluons)
        for mask in range(1 << len(gluons)):
            parents = list(range(size))

            def root(v):
                while parents[v] != v:
                    v = parents[v]
                return v

            for k, e in enumerate(gluons):
                (a, b), (c, d) = occ[e]
                pairs = ((a, b), (c, d)) if (mask >> k) & 1 else ((a, d), (b, c))
                for m, n in pairs:
                    parents[root(m)] = root(n)
            loops = len({root(k) for k in range(size)})
            terms[loops - mask.bit_count()] += (-1) ** (i + j + mask.bit_count())
    value = sp.factor(-4 * sum(t * nc**p for p, t in terms.items()) / 2 ** len(gluons))
    assert sp.cancel(value + (nc**3 - 1 / nc) / 64) == 0
    return dict(
        flow=FLOW,
        gluons=gluons,
        trace=trace,
        triples=[list(t) for t in TRIPLES],
        contractions=1024,
        SU_Nc=str(value),
        SU3=str(value.subs(nc, 3)),
    )


def collinear_test():
    """Truncated matrix products with exact Gaussian rationals, through epsilon**2."""
    I, O = sp.eye(2), sp.zeros(2)

    def block(a, b, c, d):
        return a.row_join(b).col_join(c.row_join(d))

    G = [block(I, O, O, -I)] + [
        block(O, p, -p, O)
        for p in (sp.Matrix([[0, 1], [1, 0]]), sp.Matrix([[0, -sp.I], [sp.I, 0]]), sp.diag(1, -1))
    ]
    signs = [1, -1, -1, -1]
    zero = sp.zeros(4)

    def add(*terms):
        return [sum((v[i] for v in terms), zero) for i in range(3)]

    def mul(*terms):
        out = [sp.eye(4), zero, zero]
        for t in terms:
            out = [sum((out[j] * t[i - j] for j in range(i + 1)), zero) for i in range(3)]
        return out

    def const(m):
        return [m, zero, zero]

    def line(x):
        return [sum((signs[i] * row[i] * G[i] for i in range(4)), zero) for row in x]

    c, cb = sp.Matrix([1, 0, 0, 1]), sp.Matrix([1, 0, 0, -1])
    e, o = sp.Matrix([0, 1, 2, 0]), sp.zeros(4, 1)
    t = sp.Rational(2, 5)
    j, k = [t * c, e, 5 * cb / (4 * t)], [(1 - t) * c, -e, 5 * cb / (4 * (1 - t))]
    p, q = [o, o, 2 * c], [o, o, 3 * c]
    J, K, P, Q = map(line, (j, k, p, q))
    left, right = add(J, K, P, Q), add(J, K)
    s = 5 / (t * (1 - t))
    for mu in range(4):
        mid = mul(add(J, P), const(G[mu]), J)
        tied = add(*(mul(const(G[i]), mid, const(signs[i] * G[i])) for i in range(4)))
        for nu in range(4):
            gv = const(signs[nu] * G[nu])
            soft = [-signs[nu] * (2 * k[i][nu] + q[i][nu]) * sp.eye(4) for i in range(3)]
            main = add(
                mul(soft, tied), mul(add(K, [-v for v in Q]), mid, gv), mul(gv, mid, add(K, Q, Q))
            )
            out = mul(left, main, right)
            target = 4 * t * c[mu] * s * (2 * (1 - t) ** 2 + 2 * t) * signs[nu] * c[nu] * line([c])[0]
            for order, goal in enumerate((zero, zero, target)):
                diff = (out[order] - goal).applyfunc(sp.expand)
                assert diff == zero, (mu, nu, order, diff)
    return dict(
        t=str(t),
        transverse_squared=5,
        energy_ratios=[2, 3],
        matrix_components=16 * 16,
        orders=[0, 1, 2],
    )


def projected_trace():
    """Clifford traces in symbolic D. The external current projector is transverse."""
    A, B, C, M, N, D = sp.symbols("A B C M N D")
    dot0 = {"ab": C, "ac": A, "bc": B, "au": M * C - N * A, "bu": M * C - N * B, "cu": M * (A + B)}

    def dot(a, b):
        if a == b:
            assert a != "u"
            return 0
        return dot0["".join(sorted(a + b))]

    @lru_cache(None)
    def tr(word):
        if not word:
            return sp.Integer(4)
        return sum(
            (-1) ** (i - 1) * dot(word[0], word[i]) * tr(word[1:i] + word[i + 1 :])
            for i in range(1, len(word))
        )

    def tensor(i, j):
        # Rotate the trace to put b gamma^beta u between gamma_chi and gamma^chi.
        def t(word):
            if i == "g":
                return (2 - D) * tr(word + "c")
            return tr(word + i + "c" + j)

        def v(word):
            return 0 if i == "g" else dot("c", i) * tr(word + j)

        d = D - 4
        raw = (
            16 * A * C * t("u")
            + 4 * A * d * t("uba")
            + 8 * A * d * dot("u", "a") * t("b")
            + 2 * A * d**2 * t("bua")
            - 8 * C * v("uac")
            - 4 * d * dot("u", "a") * v("bac")
        )
        form = sp.cancel(raw / (64 * C))
        # The current projector fixes N = 2 C (D-3+rho).
        sp.Poly(sp.cancel(form.subs(N, C * N)), A, B, C, M, N, D)
        return form

    table = {a + b: tensor(a, b) for a, b in product("ab", repeat=2)}
    table["g"] = tensor("g", "g")
    expected = {
        "aa": A**2 * (M * C - N * A),
        "ab": -N * A**2 * B,
        "ba": -A * B * (M * C + N * A),
        "bb": A * B * (2 * M * C - N * B),
        "g": -2 * A * M * (A + B),
    }
    for label, expr in table.items():
        assert sp.expand(expr.subs(D, 4) - expected[label]) == 0
    return (A, B, C, M, N, D), table


def poles(symbols, table):
    A, B, C, M, N, D = symbols
    p = {key: expr.subs(D, 4) for key, expr in table.items()}
    la, lb, T = sp.symbols("ha hb T")
    delta = A * la + B * lb
    pww = p["aa"] * la**2 + (p["ab"] + p["ba"]) * la * lb + p["bb"] * lb**2
    fixed = 2 * pww - (T * delta + C * la * lb) * p["g"]
    target = (
        2
        * A
        * (M * C * (A * la**2 + A * la * lb + 2 * B * lb**2) + M * (A + B) * T * delta - N * delta**2)
    )
    assert sp.expand(fixed - target) == 0

    # Denominator (u+v+uv)^(1+w+k) (uv)^l, numerator u^i v^j.
    def residue(k, l, i, j):
        n = 1 + k + 2 * l - i - j
        assert k + l >= max(i, j) and n >= 0
        return (
            sp.Rational((-1) ** n, -7 * factorial(n))
            * factorial(k + l - i)
            * factorial(k + l - j)
            / factorial(k)
        )

    tests = []
    for k, l, degree in [(0, 2, 2), (0, 1, 0), (1, 1, 2), (2, 0, 2), (1, 0, 0)]:
        for i in range(degree + 1):
            tests.append([k, l, i, degree - i, str(residue(k, l, i, degree - i))])
    R = 2 * A * B / C
    value = -p["g"] * residue(1, 0, 0, 0) / 2
    for (i, j), coeff in sp.Poly(pww, la, lb).terms():
        value += 2 * coeff * (B / C) ** i * (A / C) ** j * residue(2, 0, i, j) / R
    # Integral of lambda*(1-lambda) on [0,1].
    value = sp.factor(value / 6)
    assert sp.cancel(value - A**2 * (M * C - 2 * N * B) / (28 * C)) == 0
    rho, r = sp.symbols("rho r")
    leading = sp.factor(value.subs({M: 4 * rho, N: 2 * C * (1 + rho), A: rho * r, B: rho * (1 - r)}))
    assert sp.cancel(leading - rho**3 * r**2 * (r - rho * (1 - r)) / 7) == 0
    # Order: A, B, C, E. Check the scalar powers against eq. (27.5) before
    # restoring the tensor. VW and XZ supply one extra inverse power each.
    w = sp.Symbol("w")
    common = sp.Matrix(
        [
            [w, w, w, 0],  # hard phase space
            [0, 0, -2, 0],  # LF and RG
            [-1, -1, 0, 0],  # VW and XZ
            [-1 - 2 * w, -1 - 2 * w, 0, 0],  # measured energy integrals
            [-2 * w, -2 * w, 4 * w, 0],  # change of length ratios
            [-1 - 2 * w, -1 - 2 * w, 1 + 2 * w, 0],  # scalar R^(-1-2w)
            [0, 0, 0, 4 * (1 + w) + 2 + 2 * (1 + w) - 4 + 2 * (-1 + 8 * w)],
        ]
    )
    scalar = (sp.ones(1, common.rows) * common).applyfunc(sp.expand)
    assert scalar == sp.Matrix([[-3 - 5 * w, -3 - 5 * w, -1 + 7 * w, 2 + 22 * w]])
    assert sp.expand(1 + scalar[0] + scalar[1] + scalar[3]) == -3 + 12 * w
    spin = scalar + sp.Matrix([[-1, -1, 1, 0]])  # one more R^(-1)
    spin += sp.Matrix([[0, 1, 1, 6]])  # B*C and three extra powers of s
    assert spin == sp.Matrix([[-4 - 5 * w, -3 - 5 * w, 1 + 7 * w, 8 + 22 * w]])
    # Simple endpoint residues from the surviving r-integrand.
    f = sp.cancel(leading * r ** spin[0].subs(w, 0) * (1 - r) ** spin[1].subs(w, 0) / rho**3)
    endpoint = sp.cancel((-sp.residue(f, r, 0) + sp.residue(f, r, 1)) / 5)
    assert endpoint == 4 * rho / 35 - sp.Rational(2, 35)
    power = (4 + spin[0] + spin[1] + spin[3]).subs(w, 0)
    assert power == 5
    hard = sp.integrate(rho**power * (1 - rho) * endpoint, (rho, 0, 1))
    fraction = sp.integrate(r**3 * (1 - r) ** 2 * (2 * (1 - r) ** 2 + 2 * r), (r, 0, 1))
    assert hard == sp.Rational(1, 1470) and fraction == sp.Rational(11, 420)
    return dict(
        gamma_checks_k_l_i_j_residue=tests,
        fixed_time_bracket=str(target),
        projective_residue=str(value),
        after_current=str(leading),
        hard_power_order=["A", "B", "C", "E"],
        scalar_powers=list(map(str, scalar)),
        spin_powers=list(map(str, spin)),
        hard_ratio_residue=str(endpoint),
        reduced_hard_double_pole=str(hard),
        splitting_fraction=str(fraction),
    )


def compute():
    symbols, table = projected_trace()
    return dict(
        section="28b",
        colour=colour(),
        collinear=collinear_test(),
        spin_projection={i: str(sp.factor(x)) for i, x in table.items()},
        homogeneous_integral=poles(symbols, table),
        scope="Labelled homogeneous term only. No full-spectrum conclusion.",
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS)
    result = compute()
    save_result("fermion_flow.json", result, parser.parse_args().out)
    print(result["colour"]["SU3"], result["homogeneous_integral"]["reduced_hard_double_pole"])
