"""Shared moving axes at fixed six-leg theta topology and physical b slope."""
import argparse
from collections import Counter
from functools import lru_cache
from itertools import combinations, permutations
from pathlib import Path

from common import RESULTS, read_result, save_result, digest
from theta6_verify import PAIRS, oriented, complements

PERM = tuple((i, 1-i, *p) for i in (0, 1) for p in permutations(range(2, 6)))
MAP = tuple(tuple(sum(1 << p[j] for j in range(6) if m >> j & 1)
                  for m in range(64)) for p in PERM)


def path_orbit(paths):
    blocks, maps = [], []
    for j, ren in enumerate(MAP):
        arms = tuple(tuple(ren[v] for v in path) for path in paths)
        if j == 0:
            pos = 9
            for q in arms:
                blocks.append(tuple(range(pos, pos+len(q)+1)))
                pos += len(q)+1
        for rev in (False, True):
            x = tuple(q[::-1] for q in arms) if rev else arms
            for order in ((0, 1, 2), (0, 2, 1)):
                t = tuple(x[i] for i in order)
                if not maps or t < best:
                    best, maps = t, []
                if t == best:
                    cols = tuple(i for q in order for i in (blocks[q][::-1] if rev else blocks[q]))
                    maps.append((j, cols))
    return best, maps


def groups(data):
    blocks = {}
    out, sizes = {}, {}
    for index, row in enumerate(data["records"]):
        bid = row[8]
        if bid not in blocks:
            blocks[bid] = path_orbit(data["arms"][str(bid)])
        canon, maps = blocks[bid]
        left, right = row[19:23], [v for v in row[23:27] if v]
        base = None
        stable = []
        for j, order in maps:
            ren = MAP[j]
            a = sorted((ren[v >> 8], v & 255) for v in left)
            b = sorted((ren[v >> 8], v & 255) for v in right)
            here = tuple(q[0] for q in a), tuple(q[0] for q in b)
            if base is None or here < base:
                base, stable = here, []
            if here == base:
                stable.append((j, order, tuple(q[1] for q in a+b)))
        key = canon, *base
        n = len({j for j, _, _ in stable})
        assert 48 % n == 0
        assert sizes.setdefault(key, 48//n) == 48//n
        m = 1+2*sum(row[:2])+sum(row[3:8])+row[27]
        assert row[2] == 1
        axes = out.setdefault((key, m), [])
        unique = set()
        for j, order, d in stable:
            p = PERM[j]
            c = tuple(row[2+p.index(k)] for k in range(2, 6))
            # alpha, beta, Q, U, four c's, k+4 theta lengths, then both bridge lists
            x = (row[p[0]], row[p[1]], row[3], row[27], *c, *(row[i] for i in order), *d)
            assert len(x) == 22
            unique.add(x)
        assert len(unique)*sizes[key] == row[28], (index, len(unique), sizes[key], row[28])
        axes.extend((index, bool(row[29]), x) for x in sorted(unique))
    return out, sizes


SLOTS = tuple(tuple(z for z, (i, j) in enumerate(PAIRS) if m >> i & m >> j & 1)
              for m in range(64))
IDS = {p: i for i, p in enumerate(PAIRS)}
IDS.update({(j, i): k for (i, j), k in list(IDS.items())})


@lru_cache(None)
def inner(arms):
    n, u, f = complements([list(a) for a in arms])
    return n, u, f


@lru_cache(200000)
def weights(arms, d):
    n, u, f = inner(arms)
    top = max(d[i]+d[j] for i, j in u)
    h = [0]*15
    for mask, (i, j, k) in f:
        val = d[i]+d[j]+d[k]-top
        for q in SLOTS[mask]:
            if h[q] < val:
                h[q] = val
    return top, tuple(h)


@lru_cache(100000)
def forest_values(c, h):
    a, b = (max([0]+[h[IDS[j, i]]-c[i-2] for i in range(2, 6)]) for j in (0, 1))
    Q = W = -10**9
    for parent, end in oriented():
        value = sum(h[IDS[i, j]]-c[j-2] for i, j in enumerate(parent, 2) if i != j)
        Q = max(Q, value)
        W = max(W, *(value+h[IDS[1, i]]-c[i-2]+h[IDS[0, j]] for i, j in enumerate(end, 2)))
    return a, b, Q, max(W, Q+h[0])


def add(x, y, count=1, other=1):
    return tuple(count*l+other*r for l, r in zip(x, y))


def face(k, x, w=2):
    # For a sum of true axes, test the two layers of K separately.
    if min(x[4:8]) != 0:
        return 0
    arms, left, right = k
    n = 14-len(left)-len(right)
    U, initial = weights(arms, x[8:8+n])
    if U != x[3]:
        return 0
    h = list(initial)
    for mask, value in zip(left+right, x[8+n:]):
        for i in SLOTS[mask]:
            if h[i] < value:
                h[i] = value
    a, b, Q, W = forest_values(x[4:8], tuple(h))
    if Q != x[2]:
        return 0
    return int((a, b) == x[:2]) + 2*int(W == sum(x[:3])+w)


@lru_cache(None)
def frows(c, h):
    # Coordinates c_2..c_5 and the 15 slots, then w.
    a, b, D, W = forest_values(c, h)
    picked = []
    def group(candidates):
        first = None
        for term in candidates:
            if first is None:
                first = term
                picked.append(term)
            else:
                ties.append(tuple(x-y for x, y in zip(term, first)))
                picked.append(term)
        assert first is not None
        return first
    def mark(j, val):
        if not val:
            yield (0,)*20
        for i in range(2, 6):
            if h[IDS[i, j]]-c[i-2] == val:
                t = [0]*20
                t[i-2] = -1
                t[4+IDS[i, j]] = 1
                yield tuple(t)
    ties = []
    aa, bb = group(mark(0, a)), group(mark(1, b))
    roots, mixed = [], []
    for parent, end in oriented():
        t = [0]*20
        val = 0
        for i,j in enumerate(parent, 2):
            if i != j:
                t[j-2] -= 1
                t[4+IDS[i, j]] += 1
                val += h[IDS[i, j]]-c[j-2]
        if val == D:
            roots.append(tuple(t))
        if val+h[0] == W:
            q = t[:]
            q[4] += 1
            mixed.append(tuple(q))
        for i,j in enumerate(end, 2):
            if val+h[IDS[1, i]]+h[IDS[0,j]]-c[i-2] == W:
                q = t[:]
                q[i-2] -= 1
                q[4+IDS[1,i]] += 1
                q[4+IDS[0,j]] += 1
                mixed.append(tuple(q))
    det, edge = group(roots), group(mixed)
    ties.append(tuple(x+y+z-t+int(i==19) for i, (x,y,z,t) in enumerate(zip(aa,bb,det,edge))))
    active = [j for j in range(19) if any(row[j] for row in picked)]
    unused_c = [j for j in range(4) if c[j] and j not in active]
    coeff = tuple(2*(x+y)+z+int(k<4) for k, (x,y,z) in enumerate(zip(aa,bb,det)))
    return [j-4 for j in active if j >= 4], unused_c, sorted(set(ties)), coeff


def common(k, x):
    arms, left, right = k
    n, trees, forests = inner(arms)
    d = x[8:]+(0,)
    top = x[3]
    highest = [u for u in trees if sum(d[i] for i in u) == top]
    src = [[] for _ in PAIRS]
    h = [-10**9]*15
    for mask, terms in (*forests, *((m, (i,)) for i, m in enumerate(left+right+(63,), n))):
        a = sum(d[q] for q in terms)-(top if len(terms)>1 else 0)
        for i in SLOTS[mask]:
            if h[i] < a:
                h[i] = a
                src[i].clear()
            if a == h[i]:
                src[i].append(terms)
    active, unused_c, ties, coeff = frows(x[4:8], tuple(h))
    used = {j for t in highest for j in t}
    used.update(j for i in active for term in src[i] for j in term)
    return highest, src, active, unused_c, ties, sorted(set(range(15))-used), coeff


def facerank(x, fw, m):
    import numpy as np
    from common import flint_imports
    highest, src, active, unused_c, ties, unused_d, coeff = fw
    # Columns d0..d14,c2..c5,w
    unit = np.eye(20, dtype=np.int64)
    uref = sum(unit[j] for j in highest[0])
    rows = [sum(unit[j] for j in t)-uref for t in highest[1:]]
    rows += [unit[15+j] for j in range(4) if x[4+j]==0]
    transform = np.zeros((20,20),dtype=np.int64)
    transform[:4] = unit[15:19]
    transform[19,19] = 1
    for i in active:
        v = [sum(unit[j] for j in term)-(uref if len(term)>1 else 0) for term in src[i]]
        rows.extend(t-v[0] for t in v[1:])
        transform[4+i] = v[0]
    rhs = np.vstack((rows, np.asarray(ties) @ transform))
    assert not (rhs @ np.array((*x[8:],0,*x[4:8],2))).any()
    met = np.asarray(coeff) @ transform + uref - (m-1)*unit[19]
    assert met @ np.array((*x[8:],0,*x[4:8],2)) == 0
    return (flint_imports().fmpz_mat(rhs.tolist()).rank(),
            flint_imports().fmpz_mat(np.vstack([rhs,met]).tolist()).rank())


class Table:
    """Each graph representative carries its exact real-label orbit size."""

    def __init__(self):
        self.graphs = Counter()
        self.labels = Counter()
        self.pairs = Counter()
        self.ranks = Counter()
        self.totals = Counter()
        self.maxima = Counter()

    def bucket(self, m, size, axes, tests, filtered):
        use = [x for _, ok, x in axes if ok or not filtered]
        if not use:
            return
        t = Counter(x[:2] for x in use)
        s, h = sorted((t[1, 0], t[0, 1]), reverse=True)
        shape = m, len(use), s, h, t[1, 1]
        assert sum(shape[2:]) == len(use)
        self.graphs[shape] += 1
        self.labels[shape] += size
        self.totals[m, 0] += size
        self.totals[m, 1] += len(use)*size
        self.maxima[m] = max(self.maxima[m], len(use))
        for (i, j), cert in zip(combinations(range(len(axes)), 2), tests, strict=True):
            if filtered and not (axes[i][1] and axes[j][1]):
                continue
            x, y = axes[i][2], axes[j][2]
            kind = 0 if x[:2] == y[:2] else (1 if sum(x[:2]) == sum(y[:2]) else 2)
            self.pairs[m, kind, cert[0]] += size
            if cert[0] == 4:
                self.ranks[m, cert[1]] += size

    def summary(self):
        groups = [[*v, self.graphs[v], self.labels[v]] for v in sorted(self.labels)]
        pair_rows = [[m, r, *(self.pairs[m, r, i] for i in range(5))]
                     for m, r in sorted({(m, r) for m, r, _ in self.pairs})]
        order = [[m, self.maxima[m], self.totals[m, 0], self.totals[m, 1]]
                 for m in sorted(self.maxima)]
        assert sum(sum(z[2:]) for z in pair_rows) == sum((n*(n-1)//2)*size
                                                        for _, n, *_, size in groups)
        return dict(order=order, groups=groups, pairs=pair_rows,
                    rank_tallies=[[*g, n] for g, n in sorted(self.ranks.items())])


def separator(k, m, x, y):
    """An earlier ray on the minimal common face, or disjoint normal cones."""
    s = add(x, y)
    test = face(k, s)
    if not test:
        return [0]
    if test == 1:
        return [1]  # only T is shared, so use the pure angular ray
    assert test == 3  # no W-only cases in this enumeration
    fw = common(k, s)
    if fw[3]:
        return [2, fw[3][0]]  # increase a positive unused spectator c
    if fw[5]:
        return [3, fw[5][0]]  # decrease the order of an unused length
    a, b = facerank(s, fw, m)
    assert a <= 18 and b == a+1
    return [4, a]


def compute(base=RESULTS):
    data = read_result("theta6.json.gz", base)
    out, sizes = groups(data)
    all_f, agreed = Table(), Table()
    records = []
    for (key, m), axes in sorted(out.items()):
        # At fixed m, independent marked powers and the fourteen propagator
        # powers distinguish every entry, even after forgetting the c's.
        assert len({(x[:2], x[8:]) for _, _, x in axes}) == len(axes)
        assert all(face(key, x, 1) == 3 for _, _, x in axes)
        tests = [separator(key, m, x, y) for (_, _, x), (_, _, y) in combinations(axes, 2)]
        size = sizes[key]
        all_f.bucket(m, size, axes, tests, False)
        agreed.bucket(m, size, axes, tests, True)
        if tests:
            arms, left, right = key
            records.append([list(map(list, arms)), list(left), list(right), m, size,
                            [[i, int(ok), *x] for i, ok, x in axes], tests])
    full, selected = all_f.summary(), agreed.summary()
    for result, col in ((full, 8), (selected, 11)):
        for m, mx, graph_count, axis_count in result["order"]:
            assert axis_count == sum(row[col] for row in data["slopes"] if row[0] == m)
        print("order", result["order"], "pairs", result["pairs"], flush=True)
    return dict(full=full, selected=selected, records=records,
                source=digest(data), graphs=len(sizes), graph_slopes=len(out))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base", type=Path, default=RESULTS)
    parser.add_argument("--out", type=Path, default=RESULTS)
    args = parser.parse_args()
    result = compute(args.base)
    save_result("multiplicity6t.json.gz", result, args.out)
    print("certificates", len(result["records"]), digest(result))
