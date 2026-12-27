"""Compare two distinct interpretations of the supplied all-soft chain.

The contact variant has a four-valent hard-line insertion at each internal X.
The binary one contains the soft propagator from a pair merger to that insertion.
Both retain a distinct extra pair of vertices for odd r.
"""

from itertools import product
from collections import Counter
from pathlib import Path
import argparse
import csv, io, zipfile
from common import RESULTS, digest, save_result
from side_replay import ARCHIVE, SHA, sha
from local_rank import test_direction, prime


def topology(r, binary=True):
    assert r >= 2
    s = r // 2
    half = r % 2
    left = ["L", "D", "F"] + [f"N{j}" for j in range(s)]
    right = ["R", "E", "G"]
    hard = [f"X{j}" for j in range(s)]
    if half:
        hard.insert(1, "Xe")
    middles = [f"Y{j}" for j in range(s)] + (["Ye"] if half else [])
    if binary:
        middles.extend(f"Z{j}" for j in range(1, s))
    # Measured pair D-->E. F and G are the hard 5-6 branch points.
    hardedges = [("D", "E", 0), ("D", "E", 0), ("L", "F", 0), ("G", "R", 0), ("E", "R", -1)]

    def line(points):
        hardedges.extend((u, v, -1) for u, v in zip(points, points[1:]))

    line(["F", *hard, "G"])
    line(["F", "B", "G"])
    line(["L", *reversed(left[3:]), "D"])
    soft = []

    def leaf(j):
        if j == s:
            return "B"
        return ("Z" if j and binary else "X") + str(j)

    for j in range(s):
        y = f"Y{j}"
        t = f"N{j}"
        if half and j == 0:
            soft.extend([(t, "Ye"), ("Ye", "Xe")])
            t = "Ye"
        soft.extend([(t, y), (y, leaf(j)), (y, leaf(j + 1))])
    if binary:
        soft.extend((f"Z{j}", f"X{j}") for j in range(1, s))
    graph = hardedges + [(a, b, -2) for a, b in soft]
    vs = set(left + right + hard + ["B"] + middles)
    val = Counter(x for a, b, _ in graph for x in (a, b))
    val.update(("L", "R"))
    assert all(
        val[x] == (4 if x.startswith("X") and x not in ("X0", "Xe") and not binary else 3) for x in vs
    )
    assert len(graph) - len(vs) + 1 == r + 3
    return left, right, hard, middles, graph, vs


def connected(vs, edges):
    reached = {next(iter(vs))}
    while True:
        now = len(reached)
        for i, j, e in edges:
            if i in reached or j in reached:
                reached.update([i, j])
        if now == len(reached):
            return reached == vs


def instances(r, binary=True):
    left, right, hard, middles, graph, vs = topology(r, binary)
    for a in range(len(hard) + 1):
        for b in range(2):
            for js in product((0, 1), repeat=len(middles)):
                plus = set(left + hard[:a] + (["B"] if b else []))
                plus.update(x for x, u in zip(middles, js) if u)
                minus = vs - plus
                L = []
                R = []
                cross = []
                for i, j, v in graph:
                    if i in plus and j in plus:
                        L.append((i, j, v))
                    elif i in minus and j in minus:
                        R.append((i, j, v))
                    else:
                        cross.append((i, j, v) if i in plus else (j, i, v))
                if not connected(plus, L) or not connected(minus, R):
                    continue
                assert [v for i, j, v in cross[:4]] == [0, 0, -1, -1]
                assert all(v == -2 for i, j, v in cross[4:])
                h = len(cross) - 4
                assert 0 <= h <= r
                yield (
                    (a, b, "".join(map(str, js))),
                    [("L", plus, L, [e[0] for e in cross]), ("R", minus, R, [e[1] for e in cross])],
                    [0, 0] + [1] * h,
                )


def run_one(r, binary=True, check=True):
    left, right, hard, mids, graph, vs = topology(r, binary)
    hist = Counter()
    ranks = Counter()
    rows = []
    for code, sides, c in instances(r, binary):
        q = len(c) - 2
        hist[q] += 1
        if check:
            res = test_direction(sides, c, r + 2)
            rows.append(dict(choice=code, soft_cut=q, **res))
            ranks[res["slope"], res["corank"]] += 1
    h = [hist[j] for j in range(r + 1)]
    return dict(
        r=r,
        k=r + 2,
        binary=binary,
        total=(len(hard) + 1) * 2 * 2 ** len(mids),
        connected=sum(h),
        hist=h,
        vertices=len(vs),
        degrees=3 * (r + 2) + 2 - len(graph),
        ranks={f"{a},{b}": count for (a, b), count in sorted(ranks.items())},
        rows=rows,
    )


def profile(r):
    # A cut removes edges of the trivalent soft tree. For a fixed colour of
    # each leaf, every monochromatic run of interior vertices on the path
    # must contain a same-colour attachment.
    s = r // 2
    answer = Counter()
    odd = r % 2
    for prefix in range(s + 1 + odd):
        A = [int(i < prefix) for i in range(s + odd)]
        for B in range(2):
            if odd:
                cells = [[A[1], 1], [A[0]]]
            else:
                cells = [[A[0], 1]]
            for j in range(1, s):
                cells.extend([[A[j + odd]], [1]])
            cells[-1].append(B)
            assert len(cells) == r - 1 and sum(map(len, cells)) == r + 1
            d = {(None, True, 0): 1}
            for leaves in cells:
                q = Counter()
                for (previous, connected_so_far, m), weight in d.items():
                    for color in (0, 1):
                        if previous != color and not connected_so_far:
                            continue
                        now = color in leaves or previous == color and connected_so_far
                        h = (
                            m
                            + int(previous is not None and previous != color)
                            + sum(t != color for t in leaves)
                        )
                        q[color, now, h] += weight
                d = q
            for (previous, touched, m), weight in d.items():
                if touched:
                    answer[m] += weight
    assert min(answer) == 0 and max(answer) == r
    return [answer[i] for i in range(r + 1)]


def recurrence():
    import sympy as sp

    st = list(product((0, 1), repeat=2))

    def transition(t):
        T = sp.zeros(4)
        for i, (p, b) in enumerate(st):
            for u in (0, 1):
                if p != u and not b:
                    continue
                T[i, st.index((u, int(u == t or p == u and b)))] += 1
        return T

    a, b = transition(0), transition(1)
    g0 = a * b
    g1 = b * b
    M = sp.BlockMatrix([[g0, sp.zeros(4)], [g0, g1]]).as_explicit()

    def init(t):
        return sp.Matrix([[int(z == int(p in [t, 1])) for p, z in st]])

    x0, x1 = init(0), init(1)
    v = [x0.row_join(x1), (x0 * (a + b)).row_join(x1 * b)]
    terminal = sp.Matrix([1, 2, 1, 2] * 2)
    x = sp.Symbol("x")
    poly = x**5 - 5 * x**4 + 6 * x**3 - 2 * x**2 + x - 1
    f = M**5 - 5 * M**4 + 6 * M**3 - 2 * M**2 + M - sp.eye(8)
    assert all((w * M**j * f * terminal)[0] == 0 for w in v for j in range(8))
    samples = [[int((w * M**j * terminal)[0]) for j in range(11)] for w in v]
    assert samples == [[sum(profile(2 * j + 2 + odd)) for j in range(11)] for odd in (0, 1)]
    return dict(
        matrix=[list(map(int, a)) for a in M.tolist()],
        initial=[list(map(int, w)) for w in v],
        right=list(map(int, terminal)),
        polynomial=str(poly),
        sequences=samples,
    )


def calculate(base=RESULTS, maxr=8, write=True):
    payload = ARCHIVE.read_bytes()
    assert sha(payload) == SHA
    with zipfile.ZipFile(io.BytesIO(payload)) as z:
        old = list(csv.DictReader(io.StringIO(z.read("output/family.csv").decode("utf-8"))))
    table = []
    for x in old:
        r = int(x["r"])
        values = profile(r)
        total = (r // 2 + 1 + r % 2) * 2**r
        assert len(values) == r + 1 and sum(values) <= total
        table.append(
            dict(
                r=r,
                total_binary=total,
                binary=sum(values),
                soft_cut=values,
                contact=int(x["connected"]),
            )
        )
    matrix = recurrence()
    data = []
    for r in range(2, maxr + 1):
        for binary in (False, True):
            if r <= 3 and not binary:
                continue
            item = run_one(r, binary, True)
            assert all(
                row["mD"] == -row["soft_cut"]
                and row["mU"] == -2 * (r - row["soft_cut"])
                and row["mK"] == -row["soft_cut"]
                and row["tie"]
                and row["slope"] == 2 * r + 1
                for row in item["rows"]
            )
            if binary:
                assert item["total"] == table[r - 2]["total_binary"]
                assert item["hist"] == profile(r)
                assert all(row["corank"] == 1 for row in item["rows"])
            else:
                assert item["hist"] == [
                    int(q) for q in old[r - 2]["by_number_of_soft_crossings_from_0_to_r"].split()
                ]
            print("r", r, "binary", binary, item["connected"], item["ranks"], flush=True)
            data.append(item)
    out = dict(field=prime, rank_through=maxr, chain_table=table, recurrence=matrix, details=data)
    short = dict(
        field=prime,
        rank_through=maxr,
        chain_table=table,
        recurrence=matrix,
        rank_tables=[{k: v for k, v in d.items() if k != "rows"} for d in data],
        record_digest=digest(out),
    )
    if write:
        save_result("chains.json.gz", out, base)
        save_result("chains_summary.json", short, base)
    return out, short


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    p.add_argument("--maxr", type=int, default=8, choices=range(2, 23))
    args = p.parse_args()
    calculate(args.out, args.maxr)
