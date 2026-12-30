"""Reverse the marked soft star, recover full seven-cut orbits, and join them to fan records."""

from collections import Counter, defaultdict
from itertools import product
from pathlib import Path
import argparse
from common import RESULTS, freeze, read_result, save_result
from graphs import shape, sep
from routes import asgraph, perm12, relabG, signature


def und(edge):
    return tuple(sorted(edge))


def recover(row):
    L, R = map(freeze, (row["left"], row["right"]))
    detected = list(zip(L[3][:2], R[3][:2]))
    other = list(zip(L[3][2:], R[3][2:]))
    hard = [e for e, j in zip(other, row["rho"]) if j == 0]
    soft = [e for e, j in zip(other, row["rho"]) if j == 1]
    assert len(hard) == 2 and all(j in (0, 1) for j in row["rho"])
    E, p, F = freeze(row["key"])
    assert not p
    edges = []
    for side in (L, R):
        shape(side, edges)
        for i, edge in enumerate(side[2]):
            m = sep(side, {i})
            if m and m[0] in E and row["delta"][E.index(m[0])] == 2:
                soft.append(edge)
    assert len(edges) == len(F)
    offset = len(E)
    for block, loop in zip(edges, F):
        assert len(block) == loop[0]
        soft.extend(e for e, t in zip(block, row["delta"][offset:]) if t == 2)
        offset += len(block)
    assert offset == len(row["delta"])
    assert len(soft) == 3
    (center,) = set.intersection(*(set(e) for e in soft))
    sites = set.union(*(set(e) for e in soft)) - {center}
    assert len(sites) == 3
    (p5,) = sites.intersection(hard[0])
    (p6,) = sites.intersection(hard[1])
    assert p5 != p6
    (source,) = sites - {p5, p6}
    flags = tuple(int(R[1] >> i & 1) for i in (p5, p6, center))
    assert flags == tuple(row["flags"]) and (L[1] >> source) & 1
    movers = (1 << p5) | (1 << p6) | (1 << center)
    glued = tuple(sorted(und(e) for e in list(L[2]) + list(R[2]) + detected + other))
    orbit = (glued, tuple(detected), L[0], R[0], L[1] & ~movers, R[1] & ~movers, source, p5, p6, center)
    return orbit, flags


def orbits(obj):
    groups = defaultdict(dict)
    expanded = defaultdict(set)
    for i, row in enumerate(obj["cuts"]):
        orbit, flags = recover(row)
        assert flags not in groups[orbit]
        groups[orbit][flags] = i
        n = row["n"]
        a, b = map(asgraph, (freeze(row["left"]), freeze(row["right"])))
        for perm in perm12(n):
            x, y = relabG(a, perm), relabG(b, perm)
            soft = tuple(sorted(perm[2 + j] for j, c in enumerate(row["rho"]) if c == 1))
            expanded[n].add((x, y, flags[2], soft))
            expanded[n].add((y, x, flags[2], soft))
    assert len(groups) == 135
    expected = set(product(range(2), repeat=3)) - {(0, 0, 1)}
    for group in groups.values():
        assert set(group) == expected
    assert len(obj["cuts"]) == 7 * len(groups)
    totals = {str(n): len(t) for n, t in sorted(expanded.items())}
    counts = Counter(len(s["marks"]) for s in obj["matched"])
    assert counts == {1: 858, 2: 48}
    double = Counter(len(x["orders"][0][0]) + 2 for x in obj["matched"] if len(x["marks"]) == 2)
    assert double == {5: 12, 6: 36}
    assert totals == {"4": 270, "5": 2430, "6": 9720}, totals
    return dict(
        orbits=len(groups),
        side_patterns=len(expected),
        double_matches=dict(double),
        labelled=totals,
        orbit_cut_indices=[sorted(g.values()) for g in groups.values()],
    )


def join(base=RESULTS, write=True):
    obj = read_result("routes.json.gz", base)
    out = orbits(obj)
    table = {}
    for n in (4, 5, 6):
        for row in read_result(f"fan_{n}.json.gz", base):
            current = [q for q in row["rays"] if q["slope"] == 5]
            if not current:
                continue
            u, i = row["id"]
            key = freeze(row["key"])
            ident = tuple(range(1 << n))
            target = []
            for ray in current:
                c = ray["physical"][: n - 3] + [0]
                low = min(c)
                rho = tuple(j - low for j in c)
                target.append(signature(n, key, rho, tuple(ray["delta"]), ident))
            table[n, u, i] = (key, Counter(target))
    assert len(table) == 254 and sum(sum(c.values()) for g, c in table.values()) == 267
    linked = set()
    for x in obj["matched"]:
        n = len(x["orders"][0][0]) + 2
        ref = (n, *x["id"])
        key, wanted = table[ref]
        ident = tuple(range(1 << n))
        actual = Counter(
            signature(n, key, tuple(rho), tuple(delta), ident) for rho, delta in x["orders"]
        )
        assert actual == wanted and len(x["marks"]) == sum(actual.values())
        linked.add(ref)
    assert linked == set(table)
    out.update(linked_families=len(linked), linked_rays=267, compared=len(obj["matched"]))
    if write:
        save_result("orbits.json", out, base)
    print({k: v for k, v in out.items() if k != "orbit_cut_indices"})
    return out


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    join(p.parse_args().out)
