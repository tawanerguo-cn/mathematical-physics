"""Match the supplied labelled graph to the general cut and phase calculation."""

from itertools import product
import csv, io, zipfile
from pathlib import Path
from common import save_result, RESULTS
from graphs import shape, simple, canonicalkey, combine
from fan import certify
from side_replay import sha, ARCHIVE, SHA
import sympy as sp

# Two measured daughter vertices 8 (left) and 9 (right) restore the P lines.
labels = "LUWYXZVR"
arcs = {
    "15": "LU",
    "48": "LW",
    "12": "UY",
    "2": "YX",
    "3": "YZ",
    "4": "WX",
    "5": "WZ",
    "20": "XV",
    "40": "ZV",
    "60": "VR",
}


def sheet():
    payload = ARCHIVE.read_bytes()
    assert sha(payload) == SHA
    with zipfile.ZipFile(io.BytesIO(payload)) as archive:
        return list(csv.DictReader(io.StringIO(archive.read("output/all-cuts.csv").decode("utf-8"))))


def cut_graph(word):
    s = dict(zip("WYXZV", word), L="+", U="+", R="-")
    cross = []
    internal = {"+": [(1, 8)], "-": [(7, 9)]}
    for name, edge in arcs.items():
        a, b = (labels.index(j) for j in edge)
        x, y = map(s.get, edge)
        if x == y:
            internal[x].append((a, b))
        else:
            cross.append((name, a, b) if x == "+" else (name, b, a))
    sides = []
    for op, r, v, j in [("+", 0, 8, 1), ("-", 7, 9, 2)]:
        mask = sum(1 << k for k, t in enumerate(labels) if s[t] == op) | (1 << v)
        legs = (v, v) + tuple(c[j] for c in cross)
        edges = tuple(internal[op])
        # Check connectivity before asking for the bridge data.
        A = 1 << r
        for _ in range(10):
            for i, h in edges:
                pair = (1 << i) | (1 << h)
                if A & pair:
                    A |= pair
        if A != mask:
            return None
        sides.append((r, mask, edges, legs))
    n = 2 + len(cross)
    keys = [canonicalkey(simple(n, *shape(side))) for side in sides]
    return [t[0] for t in cross], sides, combine(*keys)


from cuts import algebra
import mpmath as mp


def quotient(numer, denom, n):
    assert denom[0] != 0
    out = []
    for i in range(n + 1):
        a = numer[i] if i < len(numer) else sp.S.Zero
        out.append(
            sp.expand(
                (a - sum(denom[j] * out[i - j] for j in range(1, min(i + 1, len(denom))))) / denom[0]
            )
        )
    return out


def multiply(a, c, n=5):
    return [sp.expand(sum(a[k] * c[j - k] for k in range(j + 1))) for j in range(n + 1)]


def phase_expansion(expr, E, n=5):
    top, bot = sp.cancel(expr).as_numer_denom()

    def expand(p):
        return [
            sum(c * (sp.I * sp.pi * u) ** i / sp.factorial(i) for (u,), c in sp.Poly(p, E).terms())
            for i in range(n + 1)
        ]

    return quotient(expand(top), expand(bot), n)


def laurent_t0(n=5):
    # Coefficients of b^5 T_0 after replacing all Gamma(z) by Gamma(1+z)/z.
    b = sp.Symbol("b")
    d = 4 + 2 * b
    tn = (d - 2) * (d - 8) - sp.Rational(2, 3) * (d - 4) ** 2
    bw = -b * tn * (d - 3 + (6 + 8 * b) / (6 + 11 * b)) / (1 - 2 * b) + sp.Rational(4, 3) * (d - 2) ** 2
    rational = (d - 2) * bw / (2 * (1 + 4 * b))
    rational *= sp.prod(k + 6 * b for k in range(1, 4)) * sp.prod(k + 6 * b for k in range(1, 3))
    rational /= sp.prod(k + 12 * b for k in range(1, 7))
    rational *= sp.prod((k + 8 * b) / (k + 11 * b) for k in range(1, 6))

    def coeff(p):
        return sp.Poly(p, b).all_coeffs()[::-1]

    r = quotient(*map(coeff, sp.cancel(rational).as_numer_denom()), n)
    # (argument increment, signed multiplicity) after the three beta functions.
    args = [
        (2, 2),
        (-4, 1),
        (1, 3),
        (-2, 1),
        (3, -1),
        (6, 2),
        (12, -1),
        (8, 1),
        (3, 1),
        (11, -1),
        (-1, 2),
        (-2, -1),
    ]
    assert sum(-i * c for i, c in args) == 2  # cancelled by exp(-2 gamma_E b)
    g = [sp.S.One]
    for j in range(1, n + 1):
        g.append(
            sp.expand(
                sum(
                    sp.zeta(k) * sum(c * (-i) ** k for i, c in args) * g[j - k] for k in range(2, j + 1)
                )
                / sp.Integer(j)
            )
        )
    ans = multiply(r, g, n)
    assert ans[:2] == [sp.Rational(4, 45), -sp.Rational(19, 15)]
    return ans


def direct_t0(b):
    g = mp.gamma
    d = 4 + 2 * b
    c = mp.exp(-2 * b * mp.euler) * g(2 * b) ** 2 * g(1 - 4 * b) * g(b) ** 3 * g(1 - 2 * b) / g(3 * b)
    t = (d - 2) * (d - 8) - 2 * (d - 4) ** 2 / 3
    w = -t * (d - 3 + (6 + 8 * b) / (6 + 11 * b)) * mp.beta(1 - b, 1 - b) - 2 * (
        d - 2
    ) ** 2 / 3 * mp.beta(-b, -b)
    return (
        2
        * (d - 2)
        * b
        * c
        * mp.beta(4 + 6 * b, 3 + 6 * b)
        * mp.beta(6 + 8 * b, 3 * b)
        * w
        / (1 + 4 * b)
    )


def analyze(base=RESULTS, write=True):
    table = sheet()
    ordered = {"".join(c): cut_graph("".join(c)) for c in product("+-", repeat=5)}
    assert set(r["WYXZV"] for r in table) == {key for key, x in ordered.items() if x}
    assert len(table) == 12
    terms = algebra()["terms"]
    E = sp.Symbol("E", nonzero=True)
    raw = {k: sp.sympify(expr, locals={"d": -1, "e": -1, "t": E}) for k, expr in terms.items()}
    mult = {k: sp.cancel(v / raw["LRR"]) for k, v in raw.items()}
    assert sp.cancel(sum(mult.values())) == 0
    t0 = laurent_t0()
    with mp.workdps(100):
        b = mp.mpf("1e-10")
        residual = abs(
            mp.fsum(mp.mpf(str(q.evalf(95))) * b**j for j, q in enumerate(t0)) - b**5 * direct_t0(b)
        )
        assert residual < mp.mpf("1e-52")
    rows = []
    powers = {}
    for row in table:
        word = row["WYXZV"]
        edges, sides, key = ordered[word]
        n = len(edges) + 2
        assert edges == row["unmeasured_cut"].split()
        assert int(row["multiplicity"]) == n
        for side, label in zip(sides, ("loops_left", "loops_right")):
            assert len(side[2]) + 1 - side[1].bit_count() == int(row[label])
        r = certify(key, n)
        vector = sorted(x["slope"] for x in r["rays"])
        assert vector == list(map(int, row["slopes"].split()))
        item = dict(word=word, N=n, slopes=vector, conflicts=r["conflicts"], name=row["group"])
        if 5 in vector:
            assert word[0] == "+" and word[-1] == "-" and vector.count(5) == 1
            s = word[1:4].replace("+", "L").replace("-", "R")
            ratio = mult[s]
            assert sp.cancel(ratio - sp.sympify(row["ratio_E_exp_i_pi_b"], locals={"E": E})) == 0
            a = multiply(t0, phase_expansion(ratio, E))
            assert a[0] == sp.Rational(row["stripped_b^-5"])
            assert a[1] == sp.Rational(row["stripped_Re_b^-4"]) + sp.I * sp.pi * sp.Rational(
                row["stripped_Im_b^-4_over_pi"]
            )
            powers[s] = a
            item.update(
                sector=s,
                ratio=str(ratio),
                laurent={str(j - 5): str(q) for j, q in enumerate(a)},
                finite_L=[str(sp.expand(a[5 - j] * 5**j / sp.factorial(j))) for j in range(6)],
            )
        else:
            assert row["group"] == "-"
        rows.append(item)
    assert sum(len(x["slopes"]) for x in rows) == 53
    assert len(powers) == 7 and all(sp.expand(sum(q)) == 0 for q in zip(*powers.values()))
    for j in range(6):
        assert sp.expand(sum(sp.sympify(row["finite_L"][j]) for row in rows if "finite_L" in row)) == 0
    report = dict(
        archive=SHA,
        convention="Stripped z^(0+5b) of supplied example, before colour and couplings",
        cuts=len(rows),
        rays=53,
        exceptional=7,
        laurent_min=-5,
        laurent_max=0,
        finite_powers=list(range(6)),
        sum=["0"] * 6,
        rows=rows,
    )
    if write:
        save_result("side_join.json", report, base)
    print(len(rows), len(powers), t0[:3], mp.nstr(residual, 5))
    return report


if __name__ == "__main__":
    import argparse

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    analyze(p.parse_args().out)
