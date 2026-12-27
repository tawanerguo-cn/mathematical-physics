"""Even-subgraph test on every six-leg theta candidate, with the cut retained."""
import argparse
from collections import Counter, defaultdict
from pathlib import Path

from common import RESULTS, read_result, save_result, digest
from theta6_compare import decode
from multiplicity6t import groups


def network(record):
    (a, left, tree), (b, right, theta) = record["sides"]
    edges = [(i, j) for i, j, _ in tree]
    edges.extend((5+i, 5+j) for i, j, _ in theta)
    edges.extend((i, 5+j) for i, j in zip(left, right))
    assert len(edges) == 20
    return (a, b+5), edges


def cycle_space(edges):
    comp = list(range(14))
    path = [0]*14
    basis = []
    for k, (u, v) in enumerate(edges):
        p, q = comp[u], comp[v]
        segment = path[u] ^ path[v] ^ (1 << k)
        if p == q:
            basis.append(segment)
        else:
            for j in range(14):
                if comp[j] == q:
                    path[j] ^= segment
                    comp[j] = p
    assert len(basis) == 7 and len(set(comp)) == 1
    masks = [0]
    for col in basis:
        masks.extend([m ^ col for m in masks])
    assert len(set(masks)) == 128
    return masks


def circuits(mask, incidence, other, root_flag):
    rings = []
    while mask:
        k = (mask & -mask).bit_length()-1
        u = other[k][0]
        start = u
        word = 0
        roots = 0
        while True:
            q = incidence[u] & mask
            e = q & -q
            assert e
            mask ^= e
            word |= e
            roots |= root_flag[u]
            u ^= other[e.bit_length()-1][1]
            if u == start:
                break
        n = word.bit_count()-roots.bit_count()
        rings.append((roots, n, word))
    return sorted(rings)


def enumerate_flow(record):
    roots, edges = network(record)
    flags = [0]*14
    incidence = [0]*14
    other = []
    for j, (u, v) in enumerate(edges):
        assert u != v
        incidence[u] |= 1 << j
        incidence[v] |= 1 << j
        other.append((u, u ^ v))
    for j, x in enumerate(roots):
        flags[x] = 1 << j
    assert all(v.bit_count() == 3-bool(flags[i]) for i, v in enumerate(incidence))
    need = incidence[roots[0]] | incidence[roots[1]]
    virtual = any(z == 2 for z in Counter(tuple(sorted(e)) for e in edges[:14]).values())
    across = any(z == 2 for z in Counter(edges[14:]).values())
    graph_bubbles = int(virtual)+2*int(across)
    possible = {}
    n = 0
    for word in cycle_space(edges):
        if word & need != need:
            continue
        n += 1
        rings = circuits(word, incidence, other, flags)
        if any(size < (3 if flag in (1, 2) else 2) for flag, size, _ in rings):
            continue
        sg = int(not any(flag == 3 for flag, _, _ in rings))
        bubble = cut = marked = 0
        for flag, size, mask in rings:
            if not flag and size == 2:
                if mask >> 14:
                    assert mask & 16383 == 0
                    cut += 1
                    marked += int(bool(mask & (3 << 14)))
                else:
                    bubble += 1
        assert (not cut or across) and (not bubble or virtual)
        tag = sg, len(rings), bubble, cut, marked
        cost = sum(z[1] for z in rings), tuple(sorted((r, p) for r, p, _ in rings))
        if tag not in possible:
            possible[tag] = [0, cost, word]
        hit = possible[tag]
        hit[0] += 1
        if (cost, word) < (hit[1], hit[2]):
            hit[1:] = [cost, word]
    assert n in (32, 64)
    return graph_bubbles, n, possible


def verify_witness(data, index, word, tag):
    """Replay only by edge deletion and connectivity, independently of the cycle basis."""
    roots, edges = network(decode(data, index))
    adj = [[] for _ in range(14)]
    for k, (a, b) in enumerate(edges):
        if word >> k & 1:
            adj[a].append((b, k))
            adj[b].append((a, k))
    assert all(len(q) in (0, 2) for q in adj) and all(len(adj[r]) == 2 for r in roots)
    seen = set()
    rings = []
    for v in range(14):
        if v in seen or not adj[v]:
            continue
        stack = [v]
        component, lines = set(), set()
        while stack:
            u = stack.pop()
            if u in component:
                continue
            component.add(u)
            for z, j in adj[u]:
                stack.append(z)
                lines.add(j)
        assert len(component) == len(lines)
        seen.update(component)
        mark = sum(1 << i for i, r in enumerate(roots) if r in component)
        strong = len(component)-mark.bit_count()
        assert strong >= (3 if mark in (1, 2) else 2)
        rings.append([mark, strong, sorted(lines), sorted(component)])
    sg = int(not any(r[0] == 3 for r in rings))
    bubbles = [v[2] for v in rings if v[:2] == [0, 2]]
    actual = (sg, len(rings), sum(max(e) < 14 for e in bubbles),
              sum(min(e) >= 14 for e in bubbles), sum(any(i in (14, 15) for i in e) for e in bubbles))
    assert tag == actual
    return [index, word, list(roots), list(map(list, edges)), sorted(rings)]


def compute(base=RESULTS):
    data = read_result("theta6.json.gz", base)
    selected, sizes = groups(data)
    # For each unweighted representative collect its axes by (m, double).
    classes = defaultdict(dict)
    for (key, m), rows in selected.items():
        for i, ok, x in rows:
            if ok:
                group = (m, int(x[0] == x[1]))
                info = classes[key].setdefault(group, [i, 0])
                info[0] = min(info[0], i)
                info[1] += 1
    del selected
    print("topologies", len(classes), flush=True)
    totals, maxima, incidence, examples = {}, {}, {}, {}
    proof = []
    basis_counts = Counter()
    for key, labels in classes.items():
        weight = sizes[key]
        first = min(p[0] for p in labels.values())
        g, n, possible = enumerate_flow(decode(data, first))
        basis_counts[n] += 1
        mx = [max((t[1] for t in possible if t[0] == j), default=0) for j in (0, 1)]
        summary = [first, weight, g, n, *mx]
        packed = [[*t, val[0]] for t, val in sorted(possible.items())]
        proof.append([summary, [[*q, *v] for q, v in sorted(labels.items())], packed])
        for group, (index, axes) in [((0, 0), (first, sum(v[1] for v in labels.values()))),
                                    *labels.items()]:
            amount = axes*weight
            h = totals.setdefault(group, [0, 0, 0])
            h[0] += 1
            h[1] += weight
            h[2] += amount
            h = maxima.setdefault((*group, g, *mx), [0, 0, 0])
            h[0] += 1
            h[1] += weight
            h[2] += amount
            for tag, (count, cost, _) in possible.items():
                k = (*group, g, *tag)
                h = incidence.setdefault(k, [0, 0, 0, 0])
                h[0] += weight
                h[1] += amount
                h[2] += weight*count
                h[3] += amount*count
                if tag[1] >= 3 and (k not in examples or (cost,index) < examples[k]):
                    examples[k] = cost, index
    witnesses = []
    for k, (cost, i) in sorted(examples.items()):
        tag = k[3:]
        g, n, flows = enumerate_flow(decode(data, i))
        assert g == k[2] and flows[tag][1] == cost
        witnesses.append([*k, verify_witness(data, i, flows[tag][2], tag)])
    assert totals[0, 0][2] == sum(x[-1] for x in data["slopes"])
    for row in data["slopes"]:
        assert totals[row[0], row[2]][2] == row[-1]

    def report(table):
        return [[*k, *v] for k, v in sorted(table.items())]

    print("root constraints", dict(basis_counts), "totals", report(totals), flush=True)
    print("global maxima", [r for r in report(maxima) if r[0] == 0], flush=True)
    print("global three or more", [r for r in report(incidence) if not r[0] and r[4] >= 3],
          flush=True)
    return dict(source=digest(data), totals=report(totals), maxima=report(maxima),
                incidence=report(incidence), witnesses=witnesses,
                root_counts=[list(q) for q in sorted(basis_counts.items())], proof=sorted(proof))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base", type=Path, default=RESULTS)
    parser.add_argument("--out", type=Path, default=RESULTS)
    args = parser.parse_args()
    result = compute(args.base)
    save_result("flavour6t.json.gz", result, args.out)
    print(digest(result), flush=True)


