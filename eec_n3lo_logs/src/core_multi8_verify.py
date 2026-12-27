"""Direct labelled checks for the two last stages of the eight-leg core."""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations, permutations, product
from math import gcd

import numpy as np

from common import flint_imports, read_result, digest

PAIRS = tuple(combinations(range(8), 2))
PERMS = tuple((0, 1) + x for x in permutations(range(2, 8)))
SLOT = {ij: 6 + i for i, ij in enumerate(PAIRS)}
SLOT.update({(j, i): v for (i, j), v in SLOT.copy().items()})
INSIDE = [[] for _ in range(256)]
for _g in range(256):
    INSIDE[_g] = [k for k, (i, j) in enumerate(PAIRS) if _g >> i & _g >> j & 1]


def recover(profile, case, perm_id, orders):
    """Rebuild the uncompressed lab network and each winning source of h."""
    perm = PERMS[perm_id]
    e = [profile[0][i] for i in perm]
    z = [[profile[1][i][j] for j in perm] for i in perm]
    S = 2 * sum(e[2:]) + sum(max(z[i][:i]) for i in range(1, 8)) - z[0][1]
    theta = [e[i] + e[j] + z[i][j] for i, j in PAIRS]
    bridges, rings = case[4:]
    d = [min(theta[k] for k in INSIDE[g]) for g in bridges] + orders
    assert bridges[-1] == 255 and d[len(bridges)-1] == min(theta) == 0
    unit = np.eye(len(d), dtype=np.int64)
    ties = []
    h = [-1000]*28
    sources = [[] for _ in range(28)]

    def put(g, value, vector):
        for k in INSIDE[g]:
            assert value <= theta[k]
            if value > h[k]:
                h[k] = value
                sources[k] = []
            if value == h[k]:
                sources[k].append(vector)

    for i, g in enumerate(bridges):
        put(g, d[i], unit[i])
    pos = len(bridges)
    for size, terms in rings:
        top = max(d[pos:pos+size])
        best = [j for j in range(pos, pos+size) if d[j] == top]
        ties.extend(unit[j]-unit[best[0]] for j in best[1:])
        for i, j, g in terms:
            put(g, d[pos+i]+d[pos+j]-top, unit[pos+i]+unit[pos+j]-unit[best[0]])
        pos += size
    assert pos == len(d) and min(h) >= 0
    return e, z, S, d, h, sources, ties


def corank(ties, point):
    assert ties and not (np.asarray(ties) @ np.asarray(point)).any()
    return len(point) - flint_imports().fmpz_mat(np.asarray(ties).tolist()).rank()


def lab_rank(e, z, d, h, sources, ties):
    # Keep all original length columns, including the extra full bridge.
    dim = 9+len(d)
    unit = np.eye(dim, dtype=np.int64)
    rows = [unit[i] for i in range(8) if not e[i]]
    rows.extend(np.pad(b, (9, 0)) for b in ties)
    edges = [(0, j, -e[j], -unit[j]) for j in range(1, 8)]
    for k, (i, j) in enumerate(PAIRS):
        for source in sources[k]:
            dh = -unit[i]-unit[j]
            dh[9:] += source
            edges.append((i, j, h[k]-e[i]-e[j], dh))
    # Add the dummy last, so the maximum tree is chosen in the physical graph.
    edges.sort(key=lambda v: -v[2])
    edges.append((0, 1, z[0][1], unit[8]))
    tree = [[] for _ in range(8)]

    def path(i, j, parent=-1):
        if i == j:
            return []
        for u, value, delta in tree[i]:
            if u != parent:
                p = path(u, j, i)
                if p is not None:
                    return p+[(value, delta)]
        return None

    for i, j, value, delta in edges:
        p = path(i, j)
        if p is None:
            tree[i].append((j, value, delta))
            tree[j].append((i, value, delta))
        else:
            for high, alt in p:
                assert high >= value
                if high == value:
                    rows.append(delta-alt)
    assert all(min(x for x, _ in path(i, j)) == z[i][j] for i, j in PAIRS)
    return corank(rows, e+[z[0][1]]+d)


@lru_cache(maxsize=1)
def forests():
    # A self-parent is the stop at a root. No grounded-tree code is used.
    base, roots = [], []
    for dest in product(range(6), repeat=6):
        r = []
        for i in range(6):
            j = i
            for _ in range(6):
                if dest[j] == j:
                    r.append(j)
                    break
                j = dest[j]
            else:
                break
        if len(r) < 6:
            continue
        v = [0]*34
        for i, j in enumerate(dest):
            if i != j:
                v[SLOT[i+2, j+2]] += 1
                v[j] -= 1
        base.append(v)
        roots.append([SLOT[0, 2+j] for j in r])
    assert len(base) == 7**5
    return np.asarray(base, dtype=np.int64), np.asarray(roots, dtype=np.int64)


@lru_cache(maxsize=4096)
def forest_faces(h, c, den):
    """Use (29.7) literally. Return the Gram matrix of every winning tie."""
    base, roots = forests()
    v = np.array([*c, *(k*den for k in h)], dtype=np.int64)
    u = np.eye(34, dtype=np.int64)
    gram = np.zeros((34, 34), dtype=np.int64)
    used = np.zeros(34, dtype=bool)

    def winners(a):
        used[:] |= np.any(a != 0, axis=0)
        t = a-a[0]
        gram[:] += t.T @ t

    terms = []
    marks = []
    for m in range(2):
        t = np.stack([u[SLOT[m, i+2]]-u[i] for i in range(6)])
        terms.append(t)
        vals = t @ v
        marks.append(max(0, int(vals.max())))
        group = t[vals == marks[-1]]
        if marks[-1] == 0:
            group = np.vstack((group, np.zeros(34, dtype=np.int64)))
        winners(group)
    b = base @ v
    Q = int(b.max())
    chosen = base[b == Q]
    winners(chosen)
    mixed = b[:, None] + (terms[1] @ v)[None, :] + v[roots]
    direct = Q + int(v[SLOT[0, 1]])
    V = max(direct, int(mixed.max()))
    p, i = np.nonzero(mixed == V)
    group = base[p] + terms[1][i] + u[roots[p, i]]
    if direct == V:
        group = np.vstack((group, chosen + u[SLOT[0, 1]]))
    winners(group)
    assert not (gram @ v).any()
    return marks, Q, V, gram, np.flatnonzero(used[6:]).tolist()


def share_rank(e, z, S, d, h, sources, ties, c, den, nbridge):
    assert den > 0 and min(c) == 0 and c.count(0) >= 2
    marks, Q, V, gram, used = forest_faces(tuple(h), tuple(c), den)
    assert marks == [e[0]*den, e[1]*den]
    assert sum(c)+Q == S*den
    assert V-Q-sum(marks) == z[0][1]*den
    assert all(any(vec[j] for k in used for vec in sources[k]) for j in range(nbridge))
    sub = np.zeros((34, len(d)+6), dtype=np.int64)
    sub[:6, :6] = np.eye(6, dtype=np.int64)
    eq = [np.pad(b, (6, 0)) for b in ties]
    eq.extend(sub[i] for i in range(6) if c[i] == 0)
    for k in used:
        first = sources[k][0]
        sub[6+k, 6:] = first
        eq.extend(np.pad(t-first, (6, 0)) for t in sources[k][1:])
    # ker(A^t A R) = ker(A R) for integer matrices over the rationals.
    eq.extend(gram @ sub)
    point = c+[den*x for x in d]
    k = corank(eq, point)
    assert k == 2
    # Pin the first nonzero entry of the tested vector to zero in the
    # second kernel direction. This makes the witness unique up to scale.
    pivot = next(i for i, v in enumerate(point) if v)
    hrow = [int(i == pivot) for i in range(len(point))]
    M = flint_imports().fmpz_mat(np.asarray(eq).tolist()+[hrow])
    W, n = M.nullspace()
    assert n == 1
    witness = [int(W[i, 0]) for i in range(W.nrows())]
    g = gcd(*witness)
    if next(x for x in witness if x) < 0:
        g = -g
    witness = [v//g for v in witness]
    assert not witness[pivot] and not (np.asarray(eq) @ np.asarray(witness, dtype=object)).any()
    return k, witness


def verify(out, base):
    profiles = read_result("profiles8.json.gz", base)["8"]["profiles"]
    assert digest(profiles) == out["profiles_digest"]
    cases = out["cases"]
    fractions = defaultdict(list)
    for t in out["fractions"]:
        n = len(cases[t[1]][4])
        fractions[tuple(t[:3]+t[3+n:-7])].append(t)
    by_role, by_loops, null = Counter(), Counter(), Counter()
    witnesses = {}
    screened = 0
    for t in out["lab"]:
        pid, gid, perm_id, *order = t
        case = cases[gid]
        e, z, S, d, h, sources, ties = recover(profiles[pid], case, perm_id, order)
        assert lab_rank(e, z, d, h, sources, ties) == 1
        low = [max(0, *(h[SLOT[p, i]-6]-e[p] for p in (0, 1))) for i in range(2, 8)]
        screened += low.count(0) >= 2 and sum(low) <= S
        batch = fractions.pop(tuple(t), [])
        by_role[case[2], "lab"] += 1
        by_loops[len(case[-1]), "lab"] += 1
        for g in batch:
            assert g[3:-7] == d
            k, v = share_rank(e, z, S, d, h, sources, ties, g[-7:-1], g[-1], len(case[4]))
            witnesses[tuple(g)] = v
            null[k] += 1
            by_role[case[2], "share"] += 1
            by_loops[len(case[-1]), "share"] += 1
    assert not fractions and len(out["matches"]) == null[1] == null[0] == 0
    assert screened == out["totals"][10]
    assert sum(null.values()) == out["totals"][13]
    assert null == {2: 2020}
    return dict(forests=len(forests()[0]), lab_checked=len(out["lab"]), lower_checked=screened,
                f_corank=[[j, null[j]] for j in sorted(null)],
                witnesses=[witnesses[tuple(t)] for t in out["fractions"]],
                by_twins=[[q, by_role[q, "lab"], by_role[q, "share"]] for q in range(4)],
                by_loops=[[q, by_loops[q, "lab"], by_loops[q, "share"]] for q in (2, 3)])

