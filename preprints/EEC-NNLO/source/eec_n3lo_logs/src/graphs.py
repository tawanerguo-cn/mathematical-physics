"""Cut denominator supports for the massless vector-current EEC.

External legs have labels -1 (current), -2,-3,... (outgoing particles).
A shape is (E,p,L). E is the tuple of bridge masks; p assigns powers of
s_M**b from one-scale blocks. A remaining block is (number of edges,
loop rank, spanning-tree complements, (two-forest complement, mask) pairs).
Only the detector pair is distinguished during minimal relabelling.
"""

from collections import Counter, defaultdict
from itertools import combinations, permutations, product, combinations_with_replacement
from functools import lru_cache
import time

t0 = time.perf_counter()


def bits(x):
    while x:
        p = x & -x
        yield p.bit_length() - 1
        x -= p


def sep(side, skip):
    r, verts, edges, mark = side
    cc = [1 << v for v in range(verts.bit_length())]
    for l, (i, j) in enumerate(edges):
        if l in skip:
            continue
        if cc[i] != cc[j]:
            x = cc[i] | cc[j]
            for w in bits(x):
                cc[w] = x
    zero = cc[r]
    left = verts ^ zero
    out = []
    while left:
        x = cc[(left & -left).bit_length() - 1]
        left ^= x
        out.append(sum(1 << a for a, i in enumerate(mark) if x >> i & 1))
    return out


def shape(side, record=None):
    """Extract the cycle-matroid blocks. Optional record preserves physical edge labels."""
    root, verts, edges, mark = side
    E = len(edges)
    loop = E + 1 - verts.bit_count()
    ext = []
    block = []
    for i in range(E):
        x = sep(side, {i})
        if x:
            if x[0].bit_count() <= 1:
                return None
            if x[0].bit_count() != len(mark):
                ext.append(x[0])
        else:
            block.append(i)
    if not loop:
        return (tuple(sorted(set(ext))), ())
    parent = {i: i for i in block}

    def rep(i):
        if parent[i] != i:
            parent[i] = rep(parent[i])
        return parent[i]

    bases = [set(i) for i in combinations(block, loop) if not sep(side, i)]
    if not bases:
        return None
    base = bases[0]
    for rem in bases:
        if len(base - rem) == 1:
            i = next(iter(base - rem))
            j = next(iter(rem - base))
            parent[rep(i)] = rep(j)
    groups = defaultdict(list)
    for i in block:
        groups[rep(i)].append(i)
    loops = []
    for gr in groups.values():
        if record is not None:
            record.append([edges[j] for j in gr])
        l = len(set(gr) & base)
        alp = tuple(sorted({tuple(gr.index(k) for k in gr if k in b) for b in bases}))
        beta = []
        for sn in combinations(gr, l + 1):
            x = sep(side, (base - set(gr)) | set(sn))
            if len(x) == 1 and x[0].bit_count() >= 2:
                beta.append((tuple(gr.index(k) for k in sn), x[0]))
        if not beta:
            return None
        loops.append((len(gr), l, alp, tuple(beta)))
    return (tuple(sorted(set(ext))), tuple(loops))


@lru_cache(None)
def canon_loop(loop):
    N, l, u, f = loop
    # color refinement of edge occurrences
    C = [0] * N
    for _ in range(6):
        term = [(0, i) for i in u] + [(m, h) for h, m in f]
        tags = [
            (C[i], tuple(sorted((m, tuple(sorted(C[j] for j in t))) for m, t in term if i in t)))
            for i in range(N)
        ]
        unq = sorted(set(tags))
        nc = [unq.index(v) for v in tags]
        if nc == C:
            break
        C = nc
    groups = tuple(tuple(j for j in range(N) if C[j] == c) for c in sorted(set(C)))

    # exact twin transpositions
    def rename(inv):
        ix = lambda k: tuple(sorted(inv[j] for j in k))
        return N, l, tuple(sorted(ix(k) for k in u)), tuple(sorted((ix(k), m) for k, m in f))

    def true_twins(gc):
        for a, b in zip(gc, gc[1:]):
            inv = list(range(N))
            inv[a], inv[b] = b, a
            if rename(inv) != loop:
                return False
        return True

    def perms(pos):
        if pos == len(groups):
            yield ()
            return
        for q in (groups[pos],) if true_twins(groups[pos]) else permutations(groups[pos]):
            for p in perms(pos + 1):
                yield q + p

    return min(rename([seq.index(i) for i in range(N)]) for seq in perms(0))


@lru_cache(None)
def mapper(n):
    return tuple(
        tuple(sum(1 << p[j] for j in bits(i)) for i in range(1 << n)) for p in permutations(range(n))
    )


def relabel(raw, M):
    e, p, L = raw
    return (
        tuple(sorted(M[i] for i in e)),
        tuple(sorted((M[i], d) for i, d in p)),
        tuple(sorted(canon_loop((N, l, u, tuple((t, M[m]) for t, m in f))) for N, l, u, f in L)),
    )


def simple(n, e, L):
    p = Counter()
    loops = []
    for N, l, u, f in L:
        masks = {m for j, m in f}
        if len(masks) == 1:
            mm = next(iter(masks))
            if mm != (1 << n) - 1:
                p[mm] += l
        else:
            loops.append((N, l, u, f))
    e = set(e) | set(p)
    return (tuple(sorted(e)), tuple(sorted(p.items())), tuple(loops))


def normalize(edges):
    E = tuple(sorted(tuple(sorted(e)) for e in edges))
    V = max(max(e) for e in E) + 1
    if any(a == b for a, b in E):
        return None
    g = [[] for i in range(V)]
    for a, b in E:
        if b < 0:
            return None
        if a >= 0:
            g[a].append(b)
        g[b].append(a)
    c = [0] * V
    while True:
        keys = [(c[i], tuple(sorted(c[j] if j >= 0 else j for j in h))) for i, h in enumerate(g)]
        lab = {k: i for i, k in enumerate(sorted(set(keys)))}
        y = [lab[k] for k in keys]
        if c == y:
            break
        c = y
    cells = [[j for j in range(V) if c[j] == i] for i in range(len(set(c)))]
    best = None
    for opts in product(*(permutations(z) for z in cells)):
        perm = [0] * V
        k = 0
        for seq in opts:
            for j in seq:
                perm[j] = k
                k += 1
        cand = tuple(sorted(tuple(sorted(perm[x] if x >= 0 else x for x in e)) for e in E))
        if best is None or cand < best:
            best = cand
    return best


def cubic0():
    return {
        normalize([(0, 1), (-1, 0)] + [(j, 0 if i == j else 1) for j in (-2, -3, -4)])
        for i in (-2, -3, -4)
    }


def extend(V, graphs):
    Y = set()
    for g in graphs:
        for i, (a, b) in enumerate(g):
            for j, (c, d) in enumerate(g[: i + 1]):
                if j == i:
                    r = [(a, V), (V + 1, b), (V, V + 1), (V, V + 1)]
                else:
                    r = [(a, V), (V, b), (c, V + 1), (V + 1, d), (V, V + 1)]
                Y.add(normalize([e for h, e in enumerate(g) if h not in (i, j)] + r))
    assert None not in Y
    return Y


def contractall(G):
    labelled = set(G)
    rest = set(G)
    while rest:
        now = set()
        for g in rest:
            count = Counter(a for e in g for a in e)
            for a, b in set(g):
                if a < 0 or count[a] > 3 or count[b] > 3 or g.count((a, b)) > 1:
                    continue
                z = normalize(
                    [tuple(a if i == b else i - 1 if i > b else i for i in e) for e in g if e != (a, b)]
                )
                if z is not None:
                    now.add(z)
        rest = now - labelled
        labelled.update(now)
    return labelled


def graphs3(g):
    base = g[3][1]
    v = max(max(e) for e in g) + 1
    assert [a for a, b in g[:4]] == [-4, -3, -2, -1]
    legs = tuple(a[1] for a in g[:3][::-1])
    h = shape((base, (1 << v) - 1, g[4:], legs))
    if h is None:
        return None
    return simple(3, *h)


def collectvc():
    g = cubic0()
    T = {}
    for L in range(1, 4):
        g = extend(2 * L, g)
        print("STAR", L, len(g), round(time.perf_counter() - t0, 2), flush=True)
        s = contractall(g)
        valid = []
        for z in sorted(s):
            h = graphs3(z)
            if h is not None:
                valid.append(h)
        K = set()
        for key in valid:
            a, b, c = key
            K.add((a, b, tuple(sorted(canon_loop(u) for u in c))))
        T[L] = sorted(K)
        print(
            "LC",
            L,
            "total",
            len(s),
            "valid",
            len(valid),
            "shapes",
            len(K),
            Counter(tuple(v[0] for v in t[2]) for t in K),
            round(time.perf_counter() - t0, 2),
            flush=True,
        )
    return T


@lru_cache(None)
def routes(leaves):
    L = tuple(leaves)
    n = len(L)
    if n == 1:
        return (((), L[0], 0),)
    rest = L[1:]
    S = []
    for size in range(n - 1):
        for here in combinations(rest, size):
            first = (L[0],) + here
            second = tuple(i for i in rest if i not in first)
            for g, i, x in routes(first):
                for h, j, y in routes(second):
                    r = x + y
                    h1 = [tuple(u + x if u >= 0 else u for u in e) for e in h]
                    S.append((tuple(list(g) + h1 + [(i, r), (j + x if j >= 0 else j, r)]), r, r + 1))
    return tuple(S)


def treeall(n):
    L = set()
    for g, r, V in routes(tuple(range(-n - 1, -1))):
        L.add(normalize(list(g) + [(-1, r)]))
    return L


def graphN(g, n):
    base = g[n][1]
    v = max(max(e) for e in g) + 1
    assert len(g) >= n + 1 and g[0][0] == -n - 1 and g[n][0] == -1
    legs = tuple(a[1] for a in g[:n][::-1])
    h = shape((base, (1 << v) - 1, g[n + 1 :], legs))
    if h is None:
        return None
    return simple(n, *h)


def canonicalkey(key):
    e, p, c = key
    return (e, p, tuple(sorted(canon_loop(x) for x in c)))


def sides(n, contract=False):
    g = treeall(n)
    lmax = 6 - n
    Q = []
    for l in range(lmax + 1):
        if l:
            g = extend(n - 1 + 2 * (l - 1), g)
        data = contractall(g) if contract else g
        X = set()
        for z in data:
            q = graphN(z, n)
            if q is not None:
                X.add(canonicalkey(q))
        Q.append(X)
        print("sides", n, l, len(data), len(X), round(time.perf_counter() - t0, 1), flush=True)
    return Q


def combine(a, b):
    x, y, z = a
    w, v, u = b
    j = Counter(dict(y))
    j.update(dict(v))
    return tuple(sorted(set(x + w))), tuple(sorted(j.items())), tuple(sorted(z + u))


def mono(n, rows):
    keys = set()
    others = set(rows)
    maps = mapper(n)
    while others:
        t = next(iter(others))
        trans = {relabel(t, M) for M in maps}
        others -= trans
        keys.add(min(trans))
    return keys


def pairshapes(n, X):
    keys = set()
    others = set(X)
    maps = mapper(n)
    while others:
        t = next(iter(others))
        by = defaultdict(set)
        for M in maps:
            pair = tuple(i for i in range(n) if M[1 << i] in (1, 2))
            by[pair].add(relabel(t, M))
        for group in by.values():
            keys.add(min(group))
            others -= group
    return sorted(keys)


def twosides(n, contract=False):
    S = sides(n, contract)
    T = {}
    for i in range((6 - n) // 2 + 1):
        left = mono(n, S[i])
        right = S[-1 - i]
        X = {combine(a, b) for a in left for b in right}
        V = pairshapes(n, X)
        T[i] = V
        print(
            "left",
            n,
            i,
            len(left),
            len(right),
            len(X),
            "families",
            len(V),
            "blocks",
            Counter(tuple(x[0] for x in y[2]) for y in V),
            round(time.perf_counter() - t0, 2),
            flush=True,
        )
    return T


@lru_cache(None)
def edge_enum(deg):
    total = sum(deg)
    if not total:
        return ((),)
    if max(deg) > total // 2:
        return ()
    i = next(j for j, v in enumerate(deg) if v)
    neig = tuple(j for j in range(i + 1, len(deg)) if deg[j])
    out = []
    for c in combinations_with_replacement(neig, deg[i]):
        r = list(deg)
        r[i] = 0
        for j in c:
            r[j] -= 1
        if min(r) < 0:
            continue
        edges = tuple((i, j) for j in c)
        for z in edge_enum(tuple(r)):
            out.append(edges + z)
    return tuple(out)


def direct(n, L, including_quartic=False):
    """Independent enumeration by prescribed valences, with no loop insertion step."""
    G = set()
    raw = 0
    for n4 in range(L + 2) if including_quartic else [0]:
        n3 = 2 * L + n - 1 - 2 * n4
        V = n3 + n4
        degrees = [3] * n3 + [4] * n4
        # ordered labelled terminals on vertices, canonical first occurrence within each degree.
        for roots in product(range(V), repeat=n + 1):
            r = list(degrees)
            for i in roots:
                r[i] -= 1
            if min(r) < 1:
                continue
            possible = True
            for j, i in enumerate(roots):
                if i not in (0, n3) and (i - 1 not in roots[:j]):
                    possible = False
            if not possible:
                continue
            ext = [(i - (n + 1), u) for i, u in enumerate(roots)]
            for g in edge_enum(tuple(r)):
                s = 1
                while True:
                    y = s
                    for a, b in g:
                        flag = (1 << a) | (1 << b)
                        if flag & s:
                            s |= flag
                    if s == y:
                        break
                if s.bit_count() != V:
                    continue
                raw += 1
                G.add(normalize(list(g) + ext))
        print("VAL", n3, n4, raw, len(G), round(time.perf_counter() - t0, 2), flush=True)
    return G


def virtual_pairs():
    T = collectvc()
    double = set()
    for e, f, L in T[1]:
        for y, p, G in T[2]:
            q = Counter(dict(f))
            q.update(dict(p))
            double.add((tuple(sorted(set(e + y))), tuple(sorted(q.items())), L + G))
    return {0: T[3], 1: sorted(double)}


def check_coverage():
    """Exhaust the four- and three-valent graphs independently in the three-body case."""
    log = []
    for n in (3, 4, 5, 6):
        G = treeall(n)
        for l in range(7 - n):
            if l:
                G = extend(n - 1 + 2 * (l - 1), G)
            if n == 3 and not l:
                continue
            V = contractall(G) if n == 3 else G
            H = direct(n, l, n == 3)
            assert V <= H
            assert not any(graphN(g, n) is not None for g in H - V)
            log.append(
                dict(
                    particles=n,
                    loops=l,
                    by_edges=len(V),
                    by_degree=len(H),
                    additional_scaleless=len(H - V),
                    active=sum(graphN(g, n) is not None for g in H),
                )
            )
    return log
