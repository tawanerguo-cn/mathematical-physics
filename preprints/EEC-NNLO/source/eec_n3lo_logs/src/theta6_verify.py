"""Independent counts and explicit polynomial witnesses for theta6.py."""
from functools import lru_cache
from itertools import combinations, product
from math import comb, factorial, prod
from common import flint_imports

PAIRS = list(combinations(range(6), 2))


def census():
    out = []
    for k in range(2, 7):
        # Ordered, nonempty disjoint groups. At least three labels in the block.
        raw = decorated = 0
        for groups in product(range(1, 7), repeat=k):
            t = sum(groups)
            if 3 <= t <= 6:
                size = factorial(6) // (factorial(6-t)*prod(map(factorial, groups)))
                raw += size
                decorated += size * prod(prod(range(1, 2*j-2, 2)) for j in (*groups, 7-t))
        # Reverse all three paths and/or swap the two unrooted paths.
        factor = comb(k+3, 3)+k+1+int(k == 2)
        assert not (raw*factor % 4 or decorated*factor % 4)
        out.append([k, raw, decorated, factor, raw*factor//4, decorated*factor//4])
    assert sum(v[4] for v in out) == 103642
    assert sum(v[5] for v in out) == 173250
    return out


def components(n, edges):
    groups = list(range(n))
    for a, b in edges:
        if groups[a] == groups[b]:
            return None
        groups = [groups[a] if i == groups[b] else i for i in groups]
    return groups


def complements(arms):
    # Reconstruct every internal vertex. Test deleted edge sets by connectivity,
    # independently of the same-path interval formula in theta6_blocks.hpp.
    masks = [0, 0]
    edges = []
    for path in arms:
        here = 0
        for m in path:
            edges.append((here, len(masks)))
            masks.append(m)
            here = len(masks)-1
        edges.append((here, 1))
    assert masks.count(0) == 3
    root = masks.index(0, 2)
    n = len(edges)
    assert len(masks)+1 == n
    trees, forests = [], []
    for k in (2, 3):
        for removed in combinations(range(n), k):
            cc = components(n-1, [e for i, e in enumerate(edges) if i not in removed])
            if cc is None:
                continue
            assert len(set(cc)) == k-1
            if k == 2:
                trees.append(removed)
            else:
                mask = sum(m for i, m in enumerate(masks) if cc[i] != cc[root])
                if mask.bit_count() >= 2:
                    forests.append((mask, removed))
    assert len({m for m, _ in forests}) >= 2
    return n, trees, forests


@lru_cache(None)
def all_trees():
    trees = [p for p in combinations(range(15), 5)
             if components(6, [PAIRS[i] for i in p]) is not None]
    assert len(trees) == 1296
    return trees


@lru_cache(None)
def oriented():
    out = []
    for p in product(range(2, 6), repeat=4):
        roots = []
        for i in range(2, 6):
            for _ in range(4):
                if p[i-2] == i:
                    roots.append(i)
                    break
                i = p[i-2]
        if len(roots) == 4:
            out.append((p, tuple(roots)))
    assert len(out) == 125
    return out


def replay(data, ind):
    """FLINT rank of actual polynomial ties, including every tied slot lift."""
    import numpy as np
    row = data["records"][ind]
    code, top = row[:27], row[27]
    a, b, w, Q, *c = code[:8]
    arm = data["arms"][str(code[8])]
    k, trees, forests = complements(arm)
    bridges = [divmod(m, 256) for m in code[19:] if m] + [(63, 0)]
    lengths = code[9:9+k] + [v for _, v in bridges]
    assert len(lengths) == 15 and all(not x for x in code[9+k:19])
    assert code[4:6] == [0, 0] and w == 1
    unit = np.eye(22, dtype=np.int64)
    zero = unit[0]*0
    point = np.array(lengths+[0]*7, dtype=np.int64)

    def winners(forms, x):
        v = np.asarray(forms)
        t = v @ x
        return v[t == t.max()]

    um = winners([sum(unit[i] for i in tree) for tree in trees], point)
    assert um[0] @ point == top
    source = [(mask, sum(unit[i] for i in forest)-um[0]) for mask, forest in forests]
    source.extend((mask, unit[i]) for i, (mask, _) in enumerate(bridges, k))
    true = {}
    for i, j in PAIRS:
        both = (1 << i) | (1 << j)
        true[i, j] = true[j, i] = winners([x for m, x in source if m & both == both], point)

    def rank(rows, x, n):
        matrix = np.asarray(rows)
        assert not (matrix @ x).any() and not matrix[:, n:].any()
        rank = flint_imports().fmpz_mat(matrix[:, :n].tolist()).rank()
        assert rank == n-1
        return rank

    def differential(forms, base, x):
        selected = winners(forms, x)
        base.extend(selected[1:]-selected[0])
        return selected[0]

    def share():
        # Work on every real pair first, then substitute an actual length
        # derivative and restore all its equally high representatives.
        sf = np.array(lengths+c+[w, 0, 0])
        rhs = list(um[1:]-um[0]) + [unit[15+i] for i in range(4) if not c[i]]
        all_slots = np.eye(19, dtype=np.int64)
        slot = {ij: all_slots[i] for i, ij in enumerate(PAIRS)}
        slot.update({(j, i): v for (i, j), v in list(slot.items())})
        transform = np.asarray([true[p][0] for p in PAIRS]+list(unit[15:19]))
        scale = transform @ sf
        used = set()

        def high(forms):
            v = winners(forms, scale)
            used.update(np.nonzero(v[:, :15].any(axis=0))[0].tolist())
            terms = v @ transform
            rhs.extend(terms[1:]-terms[0])
            return terms[0]

        ta, tb = [high([all_slots[0]*0]+[slot[j, i]-all_slots[13+i] for i in range(2, 6)])
                  for j in (0, 1)]
        roots, mixed = [], []
        for parent, end in oriented():
            leaf = sum((slot[i, j]-all_slots[13+j] for i, j in enumerate(parent, 2) if i != j),
                       all_slots[0]*0)
            roots.append(leaf)
            mixed.append(leaf+slot[0, 1])
            mixed.extend(leaf+slot[1, i]-all_slots[13+i]+slot[0, j] for i, j in enumerate(end, 2))
        det, num = high(roots), high(mixed)
        for i in used:
            v = true[PAIRS[i]]
            rhs.extend(v[1:]-v[0])
        rhs.append(num-det-ta-tb-unit[19])
        assert (ta @ sf, tb @ sf, det @ sf) == (a, b, Q)
        return rank(rhs, sf, 20)

    def lab(index, origin):
        values = data["energies"][index]
        den = values[-1]
        energy = [den*a, den*b, *values[:-1]]
        x = np.array([den*v for v in lengths]+energy+[den*w])
        rhs = list(um[1:]-um[0])+[unit[15+i] for i, e in enumerate(energy) if not e]
        active = []
        for i, j in PAIRS:
            links = list(true[i, j]-unit[15+i]-unit[15+j])
            if origin in (i, j):
                links.append(-unit[15+i+j-origin])
            if (i, j) == (0, 1):
                links.append(unit[21])
            active.append(winners(links, x))
        values = np.array([v[0] @ x for v in active])
        seq = np.array(all_trees())
        costs = values[seq].sum(axis=1)
        assert costs.max()+2*sum(energy[2:]) == (sum(c)+Q+w)*den
        best = seq[costs == costs.max()]
        for i in set(best.flat):
            rhs.extend(active[i][1:]-active[i][0])
        differential([sum((active[i][0] for i in t), zero) for t in best], rhs, x)
        return rank(rhs, x, 22)

    mid = 30 + row[29]
    ea, eb = row[30:mid], row[mid+1:]
    assert ea and eb
    return [ind, k, len(trees), len(forests), share(),
            [lab(i, 0) for i in ea], [lab(i, 1) for i in eb]]


def verify(data):
    samples = {data["final"][-1]}
    seen = set()
    for index, row in enumerate(data["records"]):
        if not (row[29] and row[30+row[29]]):
            continue
        key = tuple(row[:8]+[row[27]]+row[29:])
        if key not in seen:
            samples.add(index)
            seen.add(key)
    return [replay(data, i) for i in sorted(samples)]


def external_profiles(data):
    """Recover lab profiles without a prescribed hierarchy. Compare the triple ranks."""
    from external import max_table, rank
    from itertools import permutations
    from collections import Counter

    @lru_cache(None)
    def block(i, d, top):
        _, trees, forest = complements(data["arms"][str(i)])
        assert top == max(sum(d[j] for j in t) for t in trees)
        scores = [0]*15  # full mask at order zero
        for mask, cut in forest:
            high = sum(d[j] for j in cut)-top
            if high > 0:
                for j in positions[mask]:
                    scores[j] = max(scores[j], high)
        return tuple(scores)

    @lru_cache(None)
    def graph(h, e, w, S):
        def closure(origin):
            a = [[0]*6 for _ in range(6)]
            for (i, j), value in zip(PAIRS, h):
                p = value-e[i]-e[j]
                if origin in (i, j):
                    p = max(p, -e[i+j-origin])
                a[i][j] = a[j][i] = p
            for k in range(6):
                for i, j in PAIRS:
                    a[i][j] = a[j][i] = max(a[i][j], min(a[i][k], a[k][j]))
            assert a[0][1] == w
            assert sum(max(a[i][:i]) for i in range(1, 6))-w+2*sum(e[2:]) == S
            return a

        levels = closure(0)
        assert levels == closure(1)
        return min((tuple(e[j] for j in perm),
                    tuple(tuple(levels[i][j] for j in perm) for i in perm))
                   for perm in reorder)

    reorder = [(0, 1, *p) for p in permutations(range(2, 6))]
    positions = [[v for v, (i, j) in enumerate(PAIRS) if (m >> i)&(m >> j)&1] for m in range(64)]
    catalog, weights, assignment = {}, Counter(), []
    for row in data["records"]:
        if not row[29]:
            assert row[29:] == [0, 0]
            assignment.append(-1)
            continue
        assert len(row) == 33 and row[29:31] == row[31:33] and row[29] == 1
        p = data["energies"][row[30]]
        assert p[-1] == row[2] == 1
        h = list(block(row[8], tuple(row[9:19]), row[27]))
        for item in row[19:27]:
            if item:
                m, z = divmod(item, 256)
                for i in positions[m]:
                    h[i] = max(h[i], z)
        S = sum(row[3:8])
        record = graph(tuple(h), tuple(row[:2]+p[:4]), row[2], S)
        index = catalog.setdefault(record, len(catalog))
        assignment.append(index)
        weights[index, 1+2*sum(row[:2])+S+row[27], row[27], tuple(row[4:8])] += 1
    profiles = []
    for (e, levels), i in catalog.items():
        assert i == len(profiles)
        tab, triples, n, *_ = max_table(6, e, levels, return_rows=True)
        full = rank(tab+sum(triples.values(), []))
        profiles.append([list(e), list(map(list, levels)), n, full])
    return dict(external=profiles, external_id=assignment,
                grouped=[[i, m, top, *shares, count]
                         for (i, m, top, shares), count in sorted(weights.items())])

