"""Additional-particle endpoints of the single-soft hard kernels in section 103."""

import argparse
import json
from collections import Counter
from functools import cache
from itertools import combinations, product
from pathlib import Path

from common import RESULTS, read_result, save_result
from single_shapes import delete, parent, unpack


def real_113(base):
    rec = read_result("single_shapes.json.gz", base)["by_id"]["113"]
    hard = rec["hard"]
    assert hard == 229 and rec["soft"] == 24

    @cache
    def describe(tree):
        s = parent(tree, 2) ^ 2
        skeleton = delete(tree, 2)
        pure = tuple(q for q in skeleton if not q & hard)
        clades = tuple(
            q for q in pure + (8, 16) if not any(q < y and q & y == q for y in pure)
        )
        leaves = tuple(parent(skeleton, x) & hard for x in clades)
        links = tuple(y for y in leaves if y & 192)
        both = tuple(f for f in tree if f & hard == 192)
        return s, links, both

    example = (bytes([10, 20, 33, 53, 192, 202]), bytes([24, 34, 35, 59, 68, 127]))
    counts = Counter()
    witness = []
    for fid, code in enumerate(rec["fibres"]):
        for local, (l, r, _) in enumerate(unpack(code, rec["shares"])):
            if (l, r) == example or (r, l) == example:
                witness.append([fid, local])
            a, b = describe(l), describe(r)
            if not {a[0], b[0]} & {8, 16, 24}:
                continue
            if not a[1]:
                l, r, a, b = r, l, b, a
            assert len(a[1]) == 1 and not b[1]
            owner = a[1][0]
            assert owner in (64, 128, 192)
            assert len(a[2]) == 1 + (owner == 192) and len(b[2]) <= 1
            # The opposite tree can have a hard virtuality vanishing at one end
            # of the split fraction only through (one daughter + one hard ray).
            ends = []
            for mask in r:
                h = mask & hard
                if h & 192 in (64, 128) and h & ~192 in (1, 32, 33, 4):
                    ends.append(mask)
            if b[2]:
                assert not ends
            counts["parent" if owner == 192 else "child", len(b[2]), len(ends)] += 1
    assert sum(counts.values()) == 59130 and len(witness) == 1
    return {
        "branches": [[*k, n] for k, n in sorted(counts.items())],
        "witness": witness[0],
        "trees": [list(t) for t in example],
    }


def verify_support(H, phi, low):
    """Low supports are canonical index strings, keeping no strictly positive forms."""
    low = set(low)
    if H == 2:
        assert phi == ("01",) and low <= {"0", "1"}
    elif H == 3:
        if phi == ("02",):
            assert low <= {"0", "2", "01", "12"}
            assert not any(
                pair <= low for pair in ({"0", "2"}, {"0", "01"}, {"2", "12"})
            )
        elif phi == ("01", "02"):
            assert low <= {"0", "12", "01"} and not {"0", "01"} <= low
        else:
            assert phi == ("02", "12")
            assert low <= {"2", "01", "12"} and not {"2", "12"} <= low
    else:
        assert H == 4
        if phi == ("02", "03", "13"):
            assert low <= {"01", "23", "012", "123"}
            assert not ({"01", "012"} <= low or {"23", "123"} <= low)
        elif phi == ("02", "03"):
            assert low <= {"0", "123"}
        else:
            assert phi == ("03", "13") and low <= {"3", "012"}


def real_with_ring(q):
    """Check that no ring interval carries a negative power in its exponent."""
    counts = {}
    for profile in (1, 2, 3, 5, 8):
        e, lam = q["profiles"][profile]
        block = q["blocks"][profile]
        theta = [
            min(
                (
                    e[i] + e[j] + lam[i][j]
                    for i, j in combinations(range(7), 2)
                    if mask >> i & mask >> j & 1
                ),
                default=99,
            )
            for mask in range(128)
        ]
        checked = set()
        n = 0
        for left, right, top, *_ in block["hits"]:
            assert top == 2
            n += len(block["sets"][left]) * len(block["sets"][right])
            for idx in block["sets"][right]:
                if idx in checked:
                    continue
                checked.add(idx)
                _, groups, d = block["arms"][idx]
                assert max(d) == top and len(groups) + 1 == len(d)
                assert all(
                    theta[sum(groups[i:j])] + top >= d[i] + d[j]
                    for i, j in combinations(range(len(d)), 2)
                )
        counts[profile] = {"records": n, "arms": len(checked)}
    return counts


def virtual6(q):
    block = q["blocks"][6]
    e, lam = q["profiles"][6]

    def degree(mask):
        return min(
            (
                e[i] + e[j] + lam[i][j]
                for i, j in combinations(range(7), 2)
                if mask >> i & mask >> j & 1
            ),
            default=99,
        )

    theta = list(map(degree, range(128)))
    m0 = Counter()
    m1 = Counter()
    for left, right, top, *_ in block["hits"]:
        if top not in (0, 1):
            continue
        count = len(block["sets"][left])
        for idx in block["sets"][right]:
            _, groups, d = block["arms"][idx]
            assert max(d) == top and len(groups) + 1 == len(d)
            if not top:
                assert theta[sum(groups)] == 0
                m0[len(d)] += count
                continue
            peak = tuple(i for i, x in enumerate(d) if x)
            assert peak == tuple(range(peak[0], peak[-1] + 1))
            size = len(peak)

            def h(i, j, groups=groups):
                return theta[sum(groups[min(i, j) : max(i, j)])]

            phi = tuple(
                f"{i}{j}"
                for i, j in combinations(range(size), 2)
                if h(peak[i], peak[j]) == 1
            )
            assert min(h(x, y) for x, y in combinations(peak, 2)) == 1
            low = set()
            for j, y in enumerate(d):
                if y:
                    continue
                support = "".join(str(i) for i, v in enumerate(peak) if h(j, v) == 0)
                assert support
                if len(support) < size:
                    low.add(support)
            low = tuple(sorted(low))
            verify_support(size, phi, low)
            m1[size, phi, low] += count
    assert sum(m0.values()) == 55836 and sum(m1.values()) == 240966
    assert len(m1) == 41
    return {"M0": dict(m0), "M1": [[*k, n] for k, n in sorted(m1.items())]}


def colour():
    """Coefficient of 8i / 2^9: each f is -2i times a difference of traces."""
    cc = Counter()
    for flips in product((0, 1), repeat=3):
        tri = ("ast", "tbg", "lgm")
        traces = ["daobdm", "osl"] + [
            t[::-1] if f else t for t, f in zip(tri, flips, strict=True)
        ]
        nxt = []
        inds = {}
        for word in traces:
            p = len(nxt)
            for i, c in enumerate(word):
                inds.setdefault(c, []).append(p + i)
                nxt.append(p + (i + 1) % len(word))
        assert len(inds) == 9 and all(len(t) == 2 for t in inds.values())
        for bits in product((0, 1), repeat=9):
            parent = list(range(len(nxt)))

            def find(i, parent=parent):
                while parent[i] != i:
                    i = parent[i]
                return i

            for (u, v), flag in zip(inds.values(), bits, strict=True):
                i, j = (nxt[u], nxt[v]) if flag else (nxt[v], nxt[u])
                parent[find(u)] = find(i)
                parent[find(v)] = find(j)
            degree = len({find(i) for i in parent}) - sum(bits)
            cc[degree] += (-1) ** (sum(bits) + sum(flips))
    out = {k: v for k, v in cc.items() if v}
    assert out == {2: 1, 0: -1}
    return out


def lorentz():
    def dot(a, b):
        return a[0] * b[0] - sum(x * y for x, y in zip(a[1:], b[1:], strict=True))

    def scale(t, v):
        return tuple(t * x for x in v)

    def add(*vs):
        return tuple(map(sum, zip(*vs, strict=True)))

    def vertex(a, b, p, q, r):
        assert not any(add(p, q, r))
        return add(
            scale(dot(a, b), add(p, scale(-1, q))),
            scale(dot(a, add(q, scale(-1, r))), b),
            scale(dot(b, add(r, scale(-1, p))), a),
        )

    n = (1, 0, 0, 1)
    A = (1, 1, 0, 0)
    B = (1, -1, 0, 0)
    k1 = (1, 0, 1, 0)
    k2 = (1, 0, 0, -1)
    assert all(dot(p, p) == 0 for p in (A, B, k1, k2, n))
    w = vertex(A, n, scale(-1, add(k1, n)), n, k1)
    c = vertex(B, n, k2, scale(-1, add(k1, k2)), k1)
    assert dot(w, c) == -10 and 2 * dot(A, add(k1, n)) == 4
    return {"W": w, "S": c, "dot": dot(w, c)}


def compute(base=RESULTS):
    rings = read_result("ring7.json.gz", base)
    obj = {
        "real_113": real_113(base),
        "real_with_ring": real_with_ring(rings),
        "virtual_6": virtual6(rings),
        "colour": colour(),
        "lorentz": lorentz(),
    }
    return json.loads(json.dumps(obj))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS)
    parser.add_argument("--source", type=Path)
    cfg = parser.parse_args()
    result = compute(cfg.source or cfg.out)
    save_result("hard_single.json", result, cfg.out)
    print(result["real_113"], result["colour"], result["lorentz"])
    print(result["virtual_6"]["M0"], len(result["virtual_6"]["M1"]))
