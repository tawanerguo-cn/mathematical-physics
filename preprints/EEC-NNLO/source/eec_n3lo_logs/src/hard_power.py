"""Finite checks for the seven hard endpoints of the W graphs (section 45).

The parent current has two quark edges. We enumerate the full even-subgraph
space and do not assume a colour factor or a chosen flavour on any one line.
A collapsed four-gluon vertex is treated as two cubic vertices joined by
a numerator p^2. Its two momentum factors obey the same lower bounds.
"""

import argparse
from collections import Counter, defaultdict
from itertools import product
from pathlib import Path
import tree_routes as tr
from common import RESULTS, digest, save_result

R = tr.A | tr.B
C = tr.H | tr.J
hard = tr.HARD
AXES = ((0, 0, 1), (0, 1, 0), (0, 1, 1), (1, 0, 0), (1, 0, 1), (1, 1, 0), (1, 1, 1))


def even(vertices, edges, roots):
    """Each chord set has a unique completion to even degrees on a tree."""
    links = defaultdict(list)
    for k, (a, b) in enumerate(edges):
        links[a].append((k, b))
        links[b].append((k, a))
    reached = [min(vertices)]
    tree = []
    for i in reached:
        for k, j in links[i]:
            if j not in reached:
                tree.append((k, j, i))
                reached.append(j)
    assert set(reached) == vertices
    chords = sorted(set(range(len(edges))) - {k for k, _, _ in tree})
    assert len(chords) == 6
    for mask in range(1 << len(chords)):
        deg = Counter()
        F = set()

        def take(k):
            a, b = edges[k]
            deg[a] += 1
            deg[b] += 1
            F.add(k)

        for t, k in enumerate(chords):
            if mask >> t & 1:
                take(k)
        for k, j, i in reversed(tree):
            if deg[j] % 2:
                take(k)
        assert all(v in (0, 2) for v in deg.values())
        if all(deg[j] == 2 for j in roots):
            yield F


def denom(m, x, j, d):
    inside = [v for v, flag in ((x, tr.H), (j, tr.J)) if m & flag]
    nr = (m & R).bit_count()
    if not nr:
        assert m == C
        return x + j
    if nr == 2:
        inside.append(d)
    return min(inside)


def analyse(t):
    kind, place, ns, L, Rc = t
    col, es, paths, Y = tr.graph(t)
    endpoints = list(es)
    vs = {v for e in endpoints for v in e}
    roots = {s + str(hard) for s in "LR"}
    choices = list(even(vs, endpoints, roots))
    assert len(choices) == 16 and len({tuple(sorted(x)) for x in choices}) == 16
    inci = {v: [i for i, e in enumerate(endpoints) if v in e] for v in vs}
    groups = Counter()
    for ax in AXES:
        x, j, d = ax
        v = max(x, j)
        m = min(x, j)
        D = x + j
        phi = {"h": x, "j": j, "N": m}[place]
        S = sum(denom(q, x, j, d) for q in (*L, *Rc))
        scalar = j + 3 * x + d - (v + phi) - S
        coeff = (2 * (j + x) + 6 * v + 5 * d, v + d, x)
        degrees = {e: (v, True) for e in Y}
        degrees["P", "W"] = v + d, False
        for label, pp in paths.items():
            grade = {tr.H: x, tr.J: j, tr.A: 0, tr.B: 0}[label]
            for e in pp:
                degrees[e] = grade, bool(label & R)
        for side, seq in (("L", L), ("R", Rc)):
            for label in seq:
                dst = side + str(label)
                src = side + str(tr.parent(seq, label, hard))
                val = min(
                    ([0] if label & R else []) + [u for bit, u in ((tr.H, x), (tr.J, j)) if bit & label]
                )
                isr = bool(label & R) and all(
                    not (label & bit) or u > 0 for bit, u in ((tr.H, x), (tr.J, j))
                )
                if label == C and ns == side and place == "N":
                    degrees[src, "n"] = degrees["n", dst] = (val, isr)
                else:
                    degrees[src, dst] = val, isr
        assert set(degrees) == set(endpoints)
        costs = [degrees[e][0] for e in endpoints]
        mins = {a: min(costs[i] for i in inci[a]) for a in vs}
        assert all(mins[r] == 0 for r in roots)
        uniform = sum(mins.values())
        assert uniform == 2 * v + j + phi + sum(C in q for q in (L, Rc)) * m
        base = scalar + uniform
        if not v:
            A = {"W", "Z", "a", "b"} | {s + str(R) for s, q in zip("LR", (L, Rc)) if R in q}
            boundary = {i for i, e in enumerate(endpoints) if len(A.intersection(e)) == 1}
            assert all(degrees[e][1] or e == ("P", "W") for e in endpoints if A.intersection(e))
            r = len(A) - 4
            assert len(boundary) == 6 - r and scalar == 1 - r
            assert any(set(endpoints[i]) & roots for i in boundary)
            # In twice the power, V_A-B_A+F_boundary comes from the boost.
            lower = min(2 * scalar + len(A) - len(boundary) + len(boundary & F) for F in choices)
            assert lower >= 1
            tag = "boost"
        elif base == 0:
            assert ax == (0, 1, 1) and S == 4
            jet = {
                a
                for a in vs
                if a not in roots
                and all(costs[i] > mins[a] or degrees[endpoints[i]][1] for i in inci[a])
            }
            assert len(jet) >= 6
            assert all(any(degrees[endpoints[i]][1] for i in inci[u]) for u in roots)
            lows = []
            for F in choices:
                ferm = {a for e in F for a in endpoints[e]}
                assert roots <= ferm
                # One momentum per derivative vertex, one per fermion edge.
                assert len(vs - ferm) + len(F) == 12
                gap = sum(costs[k] for k in F) - sum(mins[a] for a in ferm)
                assert gap >= 0
                if gap:
                    lows.append(2 * gap)
                    continue
                assert all(costs[i] == mins[a] == mins[b] for i in F for a, b in [endpoints[i]])
                nj = len(jet - ferm) + sum(degrees[endpoints[i]][1] for i in F)
                assert nj >= 7
                lows.append(2 * (nj - 6))
            tag = "null"
            lower = min(lows)
        else:
            assert base > 0
            lower = 2 * base
            tag = "power"
        assert lower >= 1
        groups[ax, coeff, tag, lower] += 1
    return groups, len(choices)


def compute():
    total = Counter()
    count = 0
    for t in tr.templates():
        if t[0] not in ("W-A", "W-N"):
            continue
        g, n = analyse(t)
        total.update(g)
        count += n
    assert count == 540 * 16
    tab = {}
    for ax in AXES:
        rows = [(coeff, tag, lo, k) for (a, coeff, tag, lo), k in sorted(total.items()) if a == ax]
        assert len({c for c, _, _, _ in rows}) == 1 and sum(r[3] for r in rows) == 540
        tab["".join(map(str, ax))] = dict(
            parameter=rows[0][0],
            lowest_twice_power=min(r[2] for r in rows),
            counts=[[tag, lo, k] for c, tag, lo, k in rows],
        )
    return dict(
        axes="X,J,T",
        parameter="b,zeta_s,zeta_h",
        templates=540,
        fermion_assignments=count,
        tests=7 * count,
        summary=tab,
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, default=RESULTS)
    cfg = ap.parse_args()
    data = compute()
    save_result("hard_power.json", data, cfg.out)
    print(data, digest(data))
