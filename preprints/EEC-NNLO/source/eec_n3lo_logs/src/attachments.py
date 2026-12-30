"""Section 28c. Three attachment sites and both orders on each recoil arm.

This tests a labelled family of homogeneous integrals. It is not a sum over
all diagrams, marked legs or regions. Only the Clifford representation is
shared with the section 28 checks.
"""

import argparse
from collections import Counter, defaultdict
from itertools import product
from pathlib import Path

import numpy as np
import sympy as sp

from common import RESULTS, save_result
from spin_colour import dm, P


def colour_polynomial(words):
    """Returns 64 times the colour polynomial, including i on the gluon insertion."""
    trace, *triples = words
    # Four f: (-2i)^4/2^10; five f: i*(-2i)^5/2^11.
    assert len(triples) in (4, 5)
    totals = Counter()
    for flip in product((0, 1), repeat=len(triples)):
        parts = [trace] + [w[::-1] if f else w for f, w in zip(flip, triples)]
        occurrences = defaultdict(list)
        n = 0
        for word in parts:
            for i, label in enumerate(word):
                occurrences[label].append((n + i, n + (i + 1) % len(word)))
            n += len(word)
        assert len(occurrences) == 6 + len(triples)
        assert all(len(v) == 2 for v in occurrences.values())
        # Contracting one generator either crosses the two double lines
        # or ties each line to itself with a factor -1/N.
        options = [((a, d, b, c), (a, b, c, d)) for (a, b), (c, d) in occurrences.values()]
        for contractions in product(*options):
            roots = list(range(n))

            def find(i):
                while roots[i] != i:
                    i = roots[i]
                return i

            trace_parts = 0
            for i, (a, b, c, d) in enumerate(contractions):
                trace_parts += int(contractions[i] is options[i][1])
                roots[find(a)] = find(b)
                roots[find(c)] = find(d)
            power = len({find(i) for i in range(n)}) - trace_parts
            totals[power] += (-1) ** (sum(flip) + trace_parts)
    N = sp.Symbol("N")
    return sp.expand(sum(count * N**power for power, count in totals.items()))


def colours():
    N = sp.Symbol("N")
    rows = {}
    total = [sp.S.Zero] * 3
    for a, b in product((0, 1), repeat=2):
        pre = "B" + ("x1" if a else "1x") + "Cj1"
        right = ["BDy", "DC2"] if b else ["BD2", "DCy"]
        last = ["hj2", *right, "Mxy"]
        values = [
            colour_polynomial([pre + "hM", *last]),
            colour_polynomial([pre + "Mh", *last]),
            colour_polynomial([pre + "H", *last, "HhM"]),
        ]
        assert sp.expand(values[0] - values[1] - values[2]) == 0
        total = [sp.expand(u + (-1) ** (a + b) * v) for u, v in zip(total, values)]
        rows[f"{a}{b}"] = dict(
            times_64=list(map(str, values)), SU3=[str(t.subs(N, 3) / 64) for t in values]
        )
    assert total == [0, N**3 - N**5, N**5 - N**3]
    assert rows["00"]["SU3"] == ["0", "9/4", "-9/4"]
    return dict(
        order=["parent", "quark", "gluon"],
        rows=rows,
        signed_sum_times_64=list(map(str, total)),
        signed_sum_SU3=[str(t.subs(N, 3) / 64) for t in total],
    )


def full_chain(dim):
    """All coefficients through epsilon^2, using two complete three-gluon vertices."""
    G = dm(dim)
    h = dim // 2 - 1
    signs = np.array([1] + [-1] * (dim - 1), dtype=np.int64)
    g = np.diag(signs)
    basis = np.eye(dim, dtype=np.int64)
    n = (basis[0] + basis[-1]) * pow(2, -1, P) % P
    nb = (basis[0] - basis[-1]) * pow(2, -1, P) % P

    def dot(x, y):
        return int((x % P * signs) @ (y % P)) % P

    def slash(x):
        return np.einsum("...a,aij->...ij", x % P * signs, G) % P

    def const(x):
        return np.stack([x, x * 0, x * 0])

    def leg(j, v):
        return np.stack([j * n, j * v, (-dot(v, v) * j % P) * nb]) % P

    def mul(x, y):
        return np.stack([sum((x[i] % P) @ (y[k - i] % P) for i in range(k + 1)) % P for k in range(3)])

    def vertex(p, q):
        # V_{alpha,beta,rho}(p,q,-p-q), with the external index rho first.
        return (
            np.einsum("tr,ab->trab", (p - q) * signs, g)
            + np.einsum("ta,br->trab", (p + 2 * q) * signs, g)
            - np.einsum("tb,ra->trab", (2 * p + q) * signs, g)
        ) % P

    def two_vertices(p, q, r, s):
        v1, v2 = vertex(p, q), vertex(r, s)
        return mul(v1[:, :, None, :, :] * signs, v2[:, None, :, :, :]).reshape(3, dim**2, dim**2)

    def contracted(V, U):
        T = U.reshape(3, dim**2, -1)
        return mul(V, T)

    counts = Counter()
    for trial in (0, 1):
        J, K = 2 + trial, 5 - trial
        E = J + K
        v = sum(((i + trial) ** 2 + 3) * basis[i] for i in range(1, dim - 1)) % P
        w = sum((i + 3 * trial + 1) * basis[i] for i in range(1, dim - 1)) % P
        delta = -J * K * dot(v - w, v - w) % P
        assert delta
        j, k = leg(J, v), leg(K, w)
        c = j + k
        p1, p2, m = [const(0 * n) for _ in range(3)]
        p1[2], p2[2] = (trial + 1) * n % P, (trial + 7) * n % P
        m[2] = np.arange(7, 7 + dim, dtype=np.int64) ** (trial + 1) % P
        assert dot(n, m[2])
        L, R = slash(c + p1 + p2 + m), slash(c)
        normal = two_vertices(k + p2 + m, -k - p2, k + p2, -k)
        reversed_ = two_vertices(k + p2 + m, -k - m, k + m, -k)
        for lam in basis:
            mid = mul(mul(slash(j + p1), const(slash(lam))), slash(j))
            T = mul(mul(L[:, None, None, :, :], const(G)[:, :, None, :, :]), mid[:, None, None, :, :])
            T = mul(mul(T, const(G)[:, None, :, :, :]), R[:, None, None, :, :])
            value = contracted(normal, T)
            assert not np.any(value[:2])
            pred = -4 * K * (delta * (2 * h * K * K + 3 * E * J) + E * E * J * dot(n, m[2])) % P
            pred = pred * (2 * J * dot(n, lam)) % P
            nn = np.outer(n * signs, n * signs).reshape(-1) % P
            goal = np.outer(nn * pred % P, slash(n).reshape(-1)) % P
            assert np.array_equal(value[2], goal)
            assert not np.any(contracted(reversed_, T)[:2])
            counts["gluon_chain"] += dim**2
            counts["reversed_lower_orders"] += dim**2
    return dict(D=dim, **counts)


def factors():
    b, R, E, J, K, x, d, q, p = sp.symbols("b R E J K Delta d q p")
    h = 1 + b
    # After integrating the insertion time, Gamma(-R)/Gamma(1-R)=-1/R.
    i_m_over_i = sp.cancel((1 / (2 * K)) * (-1 / R) * E ** (-1) * x * K * R)
    assert sp.cancel(i_m_over_i + x / (2 * E)) == 0
    j_tensor = -8 * J * x * (h * K**2 + E * J)
    k_tensor = -4 * K * (x * (2 * h * K**2 + 3 * E * J) + E**2 * J * i_m_over_i)
    k_over_j = sp.factor(k_tensor * J / (j_tensor * K))
    assert sp.cancel(k_over_j - 1 - E * J / (4 * (h * K**2 + E * J))) == 0

    def moment(i, j):
        return sp.rf(10 * b, i) * sp.rf(10 * b, j) / sp.rf(20 * b, i + j)

    ratio = sp.factor(-moment(4, 2) / (4 * (h * moment(3, 4) + moment(4, 2))))
    lead = ratio.subs(b, 0)
    assert lead == -sp.Rational(3, 16)
    # Relative Mellin integral for adjacent vs reversed on a recoil arm.
    swap = sp.cancel(
        sp.expand_func(sp.gamma(p + 1) * sp.gamma(q - p - 1) / (sp.gamma(p) * sp.gamma(q - p)))
    )
    assert sp.simplify(swap - p / (q - p - 1)) == 0
    assert sp.simplify(swap.subs(q, 1)) == -1
    ref = sp.Rational(8, 55125)
    result = [sp.factor(lead * ref * z) for z in (1, sp.Rational(9, 4), -sp.Rational(27, 8))]
    assert result == [-sp.Rational(1, 36750), -sp.Rational(3, 49000), sp.Rational(9, 98000)]
    return dict(
        nM_over_scalar=str(i_m_over_i),
        gluon_over_quark=str(k_over_j),
        sum_over_quark=str(ratio),
        limit=str(lead),
        recoil_swap=str(swap),
        three_sites_overall_colour_removed=str(result[0]),
        three_sites_SU3=str(result[1]),
        three_sites_four_orders_SU3=str(result[2]),
    )


def compute():
    return dict(
        section="28c",
        colour=colours(),
        P=P,
        checks=[full_chain(D) for D in (4, 6, 8)],
        factors=factors(),
        scope="Directed homogeneous terms, series insertions only. No gauge-complete sum.",
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS)
    args = parser.parse_args()
    data = compute()
    save_result("attachments.json", data, args.out)
    print(data["factors"])
