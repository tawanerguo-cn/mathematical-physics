"""Order-six single soft mark, slope 11. Recover all physical cuts of the Y templates."""
import argparse
from collections import Counter, defaultdict
from functools import lru_cache
import os
from pathlib import Path
import subprocess
import sys
import tempfile

from common import ROOT, RESULTS, digest, read_result, save_result

WORK = ROOT / ".tmp" / ".tmp_n3lo_logs" / "m11_routes"
SOURCE = ROOT / "src" / "m11_routes.cpp"
NAME = "m11_routes.json.gz"
FAMILIES = ("8", "7k", "7v", "6R", "6Tk", "6Tv", "5K", "5P", "5T")


def upper(base, stream):
    """The unchanged fibre and rectangle order of sections 64 and 70."""
    def emit(*row):
        print(*row, file=stream)
    x = read_result("single_shapes.json.gz", base)["by_id"]["40"]
    e, lam = read_result("profiles8.json.gz", base)["8"]["profiles"][40]
    assert digest(x["fibres"]) == x["fibre_digest"] and x["E"] == e
    assert x["shares"] == [[0, 0, 1, 1, 1, 2]]
    emit(8, 40, x["m"], *e, *sum(lam, []), *x["natural"], len(x["fibres"]), x["pairs"])
    for code in x["fibres"]:
        emit(code)
    data = read_result("ring7.json.gz", base)
    for index in (5, 6):
        block = data["blocks"][index]
        e, lam = data["profiles"][index]
        emit(7, index, 3+block["base"][3], *e, *sum(lam, []), len(block["arms"]),
             len(block["sets"]), len(block["hits"]), block["stats"]["pairs"])
        for arm in block["arms"]:
            emit(len(arm), *(v for seq in arm for v in (len(seq), *seq)))
        for row in block["sets"]:
            emit(len(row), *row)
        for row in block["hits"]:
            emit(*row)


def lower(base):
    """Source order retained. Role codes sent in the original port order."""
    import rings6
    import theta6_compare
    import theta6
    import planar5
    import loops3_match
    data = read_result("rings6.json.gz", base)
    assert all(r[-1] < 11 for r in data["insertions"])
    for i, row in enumerate(data["matches"]):
        if row[-1] != 11 or row[0] != 0:
            continue
        assert row[4:9] == [0, 0, 1, 1, 1]
        sides = tuple((r, ports, [(u, v, d) for (u, v), d in zip(edges, orders, strict=True)])
                      for r, _, edges, ports, orders in rings6.raw_sides(data, row))
        yield 3, i, "hsABxj", sides
    data = read_result("theta6.json.gz", base)
    for i, row in enumerate(data["records"]):
        if not row[29] or sum(row[:2]) != 1 or theta6.slope(row, row[27])[0] != 11:
            continue
        rec = theta6_compare.decode(data, i)
        assert rec["E"][:4] == (1, 0, 0, 0)
        pair = {(0, 1): "j", (1, 1): "x", (1, 2): "k"}
        roles = "shAB" + "".join(pair[e, c] for e, c in zip(rec["E"][4:], rec["c"][2:]))
        assert rec["c"][:2] == (0, 0) and roles in ("shABjx", "shABxj", "shABjk")
        yield (4 if "k" in roles else 5), i, roles, rec["sides"]
    data = read_result("loops3_matches.json.gz", base)
    for i, row in enumerate(data["matches"]):
        if row[1] == "theta":
            assert all(m < 11 for _, m in loops3_match.insertions(data, row))
        if row[-1] != 11:
            continue
        label = {"K": 6, "P": 7, "opposite": 8}[row[1]]
        sides = tuple((r, ports, [(u, v, -d) for u, v, d in edges])
                      for r, _, edges, ports in loops3_match.raw_sides(data, row))
        yield label, i, "shABj", sides


def write_input(base, path):
    with path.open("w", encoding="ascii", newline="\n") as stream:
        upper(base, stream)
        for label, index, roles, sides in lower(base):
            payload = [label, index, roles]
            for root, ports, edges in sides:
                payload.extend((root, *ports, len(edges)))
                payload.extend(v for edge in edges for v in edge)
            print(*payload, file=stream)


def compile_exe(tmp):
    exe = tmp / ("route.exe" if sys.platform == "win32" else "route")
    env = dict(os.environ, TEMP=str(tmp), TMP=str(tmp), TMPDIR=str(tmp))
    subprocess.run([os.environ.get("CXX", "g++"), "-std=c++17", "-O3", "-Wall",
                    "-Wextra", "-o", exe, SOURCE], check=True, env=env)
    return exe


# H=1,2,4,8 are h,j,A,B. The soft labels are vertices, not extra slots.
# Fixed IDs 0..5 = two first hard branchings and four hard subtrees.
# 6,7,8,9 = U_N,U_A,U_B,S, 10->11 = s, 12,13 = ordered ends of K.
# Each direction retains both original roots, which may carry s.
TREES = tuple((a, b) for a in range(1, 15) for b in range(a+1, 15)
              if min(a.bit_count(), b.bit_count()) >= 2 and (a & b) in (0, a))
SITES = ("A+", "A-", "B+", "B-", "WN", "WA", "WB")
PAIR = tuple((a, b, swap) for a in range(7) for b in range(7)
             for swap in range(1+(a == b)))


def number(a, b):
    return 16*min(a, b)+max(a, b)


def packed(u, v, h, d):
    assert 0 <= d <= 3 and u != v
    return number(u, v)*64+4*h+d


def decode(key):
    """Actual roots and 20 edges (u,v,H,d), first h and s with d=-1."""
    a = key[0]
    edges = [(a//16 % 16, a % 16, 1, -1), (10, 11, 0, -1)]
    edges.extend((u >> 10, u >> 6 & 15, u >> 2 & 15, u & 3) for u in key[1:])
    return (a//4096, a//256 % 16), edges


def hard():
    """All 270 labelled hard attachments and seven ordinary positions each."""
    assert len(TREES) == 15 and len(PAIR) == 56
    for sigma in range(2):
        for left, L in enumerate(TREES):
            for right, R in enumerate(TREES):
                if 3 not in (L, R)[sigma]:
                    continue
                for location in (1, 2, 3):
                    arms = {}
                    slots = [(side, side, None, 15, 0) for side in (0, 1)]
                    for side, (A, B) in enumerate((L, R)):
                        ids = {15: side, A: 2+2*side, B: 3+2*side}

                        def parent(q):
                            return ids[min((m for m in ids if m != q and m & q == q),
                                           key=int.bit_count)]

                        for m in (A, B):
                            start, stop, d = parent(m), ids[m], int(m == 3)
                            if side == sigma and m == location:
                                slots.append((side, start, 6, 3, 1))
                                start = 6
                            slots.append((side, start, stop, m, d))
                        for h in (1, 2, 4, 8):
                            v = parent(h)
                            if side == sigma and location == h:
                                slots.append((side, v, 6, h, 1))
                                v = 6
                            arms[side, h] = v
                    assert len(slots) == 7
                    yield (sigma, left, right, location), arms, slots


def path(edges, start, inside, stop, h, power):
    for nxt in (*inside, stop):
        edges.append(packed(start, nxt, h, power))
        start = nxt


def templates():
    """Build keys without using any labels, graph edges or cuts from the search."""
    for (sigma, left, right, location), arms, slots in hard():
        base = [packed(u, v, h, d) for _, u, v, h, d in slots if v is not None]

        def make(kind, s, jorder, chain, insert, hnode=None, hside=None, branch=-1):
            roots = [0, 1]
            edges = base.copy()
            if branch >= 0:
                side, u, v, h, d = slots[branch]
                assert s == 10+side
                if v is None:
                    roots[side] = s
                else:
                    edges.remove(packed(u, v, h, d))
                    edges.append(packed(s, v, h, d))
                edges.append(packed(u, s, h, d))
            l, r = arms[0, 1], arms[1, 1]
            if hnode is not None:
                if hside == 0:
                    edges.append(packed(l, hnode, 1, 2))
                    l = hnode
                else:
                    assert hside == 1
                    edges.append(packed(r, hnode, 1, 2))
                    r = hnode
            path(edges, arms[0, 2], jorder, arms[1, 2], 2, 2)
            extra = [[] for _ in SITES]
            for i, v in insert:
                extra[i].append(v)
            path(edges, arms[0, 4], [*extra[0], 7, *extra[1]], arms[1, 4], 4, 1)
            path(edges, arms[0, 8], [*extra[2], 8, *extra[3]], arms[1, 8], 8, 1)
            for x in (6, 7, 8):
                path(edges, 9, extra[x-2], x, 0, 2)
            path(edges, 12, chain, 13, 0, 3)
            assert len(edges) == 18
            hdr = (16*roots[0]+roots[1])*256+16*l+r
            key = (hdr, *sorted(edges))
            info = (kind, sigma, left, right, location, s, tuple(jorder), tuple(chain),
                    tuple(insert), hnode, hside, branch)
            return key, info

        for a, b, rev in PAIR:
            for s in (10, 11):
                sequence = [(a, s), (b, 13)]
                if rev:
                    sequence.reverse()
                for j in ((s, 12), (12, s)):
                    yield make("C0", s, j, (), [(site, 21-v if v in (10, 11) else v)
                                                for site, v in sequence])
                yield make("C1RR", s, (12,), (21-s,), sequence)
        for a in range(7):
            for slot, (side, *_) in enumerate(slots):
                s = 10+side
                yield make("C1X", s, (12,), (21-s,), [(a, 13)], branch=slot)
            for s in (10, 11):
                for j in ((s, 12), (12, s)):
                    yield make("C1jj", s, j, (21-s,), [(a, 13)])
                yield make("C1hj", s, (12,), (21-s,), [(a, 13)], s, s-10)
                for side in range(2):
                    yield make("C1jh", s, (s,), (21-s,), [(a, 13)], 12, side)
                    yield make("C1R", s, (12,), (21-s,), [(a, s)], 13, side)
                yield make("C2", None, (12,), (s, 21-s), [(a, 13)])


def cuts(info, central=False):
    """Yield (left mask, code of x or zero). Explicit x,y labels when both cut."""
    kind, sigma, _, _, _, s, j, chain, insert, hnode, hside, _ = info
    return words(kind, sigma, s, j, chain, insert, hnode, hside, central)


@lru_cache(None)
def words(kind, sigma, s, j, chain, insert, hnode, hside, central):
    slots = [[] for _ in SITES]
    for site, v in insert:
        slots[site].append(v)
    y = [(9, *slots[t], t+2) for t in (4, 5, 6)]
    ties = [(v, (7, 7, 8, 8, 9)[i]) for i, v in insert if i < 5]
    if hnode is not None:
        ties_h = (hnode, hside)
    else:
        ties_h = None
    result = []
    for bits in range(32):
        mask = 13 | 1024 | ((1-sigma) << 6) | ((bits & 7) << 7) | ((bits & 24) << 9)

        def left(v):
            return mask >> v & 1

        def crossings(seq):
            return [number(a, b) for a, b in zip(seq, seq[1:]) if left(a) != left(b)]

        if ties_h and left(hnode) == hside:
            continue
        if bool(kind == "C0" and left(j[0]) != left(j[1])) != central:
            continue
        if sum(left(a) != left(b) for a, b in ties) > int(kind == "C1RR"):
            continue
        if len(crossings((0, *j, 1))) != 1:
            continue
        if len(crossings((0, *slots[0], 7, *slots[1], 1))) != 1:
            continue
        if len(crossings((0, *slots[2], 8, *slots[3], 1))) != 1:
            continue
        if len(crossings((12, *chain, 13))) > 1:
            continue
        groups = list(map(crossings, y))
        if any(len(t) > 1 for t in groups) or all(groups):
            continue
        real = sum(groups, [])
        result.extend((mask, x) for x in (real if len(real) == 2 else (0,)))
    return tuple(sorted(result))


def read_keys(path):
    lookup = {}
    for line in path.open(encoding="ascii"):
        i, *k = map(int, line.split())
        lookup[tuple(k)] = i
    assert len(lookup) == 134190 and set(lookup.values()) == set(range(len(lookup)))
    return lookup


def indexed(path):
    for line in path.open(encoding="ascii"):
        fields = line.split()
        perm = fields.pop(5)
        label, i, *parts = map(int, fields)
        assert len(parts) == (12 if label in (4, 5) else 6)
        yield label, i, perm, [tuple(parts[j:j+3]) for j in range(0, len(parts), 3)]


# Each row describes one full two-forest height table up to nonpositive entries.
UV = ((2, 1), (1, 1), (2, 0), (1, 0), (0, 1), (1, 0), (0, 0), (0, 0), (0, 0))


def verify_heights(u, v, values):
    from itertools import combinations
    n = 5+u+v
    g = [[0]*n for _ in range(n)]
    c = (0, 0, 1)+(1,)*u+(2,)*v
    E = (1, 0, 0, 0, 0)+(1,)*(u+v)
    ids = [(i, j) for i in range(n) for j in range(i)]
    for (i, j), d in zip(ids, values, strict=True):
        g[i][j] = g[j][i] = d
        collinear = {0, 1, 4} | ({n-1} if v else set())
        assert d <= E[i]+E[j]+int({i, j} <= collinear)
    for lab in (False, True):
        a = E if lab else E[:2]+c
        h = [r[:] for r in g]
        t, step = [0]*n, []
        for k in range(2, n):
            keep = [0, 1, *range(k+1, n)]
            allowed = keep if lab else keep[2:]
            z = a[k]+max([t[k], *(h[k][i]-a[i] for i in allowed)])
            step.append((k, z, t[k], h[k][:]))
            for i in keep:
                t[i] = max(t[i], t[k]+h[k][i]-z)
            for i, j in combinations(keep, 2):
                h[i][j] = h[j][i] = max(h[i][j], h[k][i]+h[k][j]-z)
        back = list(a)
        for k, z, base, row in reversed(step):
            use = range(k+1, n) if lab else (0, 1, *range(k+1, n))
            back[k] = z-max([base, *(row[i]-back[i] for i in use)])
        assert tuple(back) == (E[:2]+c if lab else E)
        assert sum(q[1] for q in step) == 1+2*u+3*v
    return g, c


def degree_set(u, v, g):
    """Outer spanning trees. Suppress absent zero-level Green edges.
    For v=0 impose zero incidence at j on the wide quotient.
    """
    from itertools import combinations
    n = len(g)
    near = {0, 1, 4} | ({n-1} if v else set())
    E = [1, 0, 0, 0, 0]+[1]*(u+v)
    root = [0 if i in near else 1 if i == 2 else 2 if i == 3 else i-2
            for i in range(n)]
    edges = [(0, 1, 1, 2), (0, 2, 1, 3)]  # thermal edges
    for i, j in combinations(range(n), 2):
        if not v and 4 in (i, j):
            continue
        if root[i] != root[j] and g[i][j] == E[i]+E[j] > 0:
            edges.append((root[i], root[j], i, j))
    result = set()
    for trial in combinations(edges, 2+u):
        parent = list(range(3+u))
        deg = [0]*n
        for a, b, i, j in trial:
            x, y = parent[a], parent[b]
            if x == y:
                break
            parent = [x if z == y else z for z in parent]
            deg[i] += 1
            deg[j] += 1
        else:
            result.add((deg[2], deg[3], *deg[5:5+u]))
    return tuple(sorted(result))


BASIS = (((1, 1),), ((1, 1, 1), (1, 1, 3)),
         ((2, 1, 1, 1), (1, 1, 2, 3), (1, 1, 3, 2)))


def chain_basis(u, g):
    """No auxiliary energy powers are needed for a real K sharing a node with s."""
    from itertools import combinations
    k = 5+u
    assert g[0][k] == 3
    near = (0, 1, 4, k)

    def val(i):
        return int(i == 0 or i >= 5)

    def vectors(n, edges):
        for trial in combinations(edges, n-1):
            parent = list(range(n))
            degree = [0]*(k+1)
            for a, b, i, j in trial:
                x, y = parent[a], parent[b]
                if x == y:
                    break
                parent = [x if z == y else z for z in parent]
                degree[i] += 1
                degree[j] += 1
            else:
                yield degree

    near_terms = [(a, b, i, j) for a, i in enumerate(near) for b, j in enumerate(near)
                  if a < b and g[i][j] == 1+val(i)+val(j)]
    merged = [(max(0, a-1), b-1, i, j) for a, b, i, j in near_terms if b > 1]
    t = {(z[4], z[k]) for z in vectors(4, near_terms)}
    d = {(z[4], z[k]) for z in vectors(3, merged)}
    assert (1, 1) in d
    triple = (1, 3) in t
    assert (1, 2) in t or (not triple and (2, 2) in t)
    at = [0 if i in near else 1 if i == 2 else 2 if i == 3 else i-2
          for i in range(k+1)]
    edges = [(0, 1, 1, 2), (0, 2, 1, 3)]
    edges.extend((at[i], at[j], i, j) for i, j in combinations(range(k+1), 2)
                 if at[i] != at[j] and g[i][j] == val(i)+val(j) > 0)
    z = {(a[2], a[3], *a[5:5+u], a[k]) for a in vectors(3+u, edges) if a[4] == 0}
    assert all((*b, 0) in z for b in BASIS[u])
    assert triple or (*BASIS[u][0], 1) in z
    return int(triple)


def check_classes(path):
    by, counts, end = defaultdict(list), Counter(), Counter()
    real_chain = Counter()
    for line in path.open(encoding="ascii"):
        size, label, s0, h0, s1, h1, *val = map(int, line.split())
        assert h0 == h1 == 0 and max(s0, s1) == 1
        counts[label] += size
        end[label, s0, s1] += size
        u, v = UV[label]
        g, _ = verify_heights(u, v, val)
        if v and g[0][-1] == 3:
            real_chain[label, chain_basis(u, g)] += size
        support = degree_set(u, v, g)
        assert set(BASIS[u]) <= set(support)
        by[support].append([label, s0, s1, size, val])
    certs = []
    for j, k in enumerate(BASIS):
        assert len(k) == j+1
        assert all(sum(e[i] for e in k) == 2*len(k) for i in range(2, 2+j))
        assert all(sum(e[i] for e in k) < 2*len(k) for i in range(2))
    for support, cases in sorted(by.items()):
        certs.append(dict(support=support, cases=cases))
    return (certs, counts, [[*k, n] for k, n in sorted(end.items())],
            [[*k, n] for k, n in sorted(real_chain.items())])


# A source row is index, direct (key,mask,x), permutation in source numbering,
# mirror (key,mask,x), then both with A/B swapped for the theta orbits.
def row_format(label):
    from struct import Struct
    return Struct("<IIHB7sIHB"+("IHBIHB" if label in (4, 5) else ""))


def source_rows(result, name):
    """Decode all rows in one family. Permutations apply to the direct cut."""
    fmt = row_format(FAMILIES.index(name))
    for i, key, mask, x, vertices, *rest in fmt.iter_unpack(bytes.fromhex(result["sources"][name])):
        perm = tuple(int(z, 16) for z in vertices.hex())
        pairs = [(key, mask, x)]+[tuple(rest[j:j+3]) for j in range(0, len(rest), 3)]
        yield i, perm, pairs


def geometry(result):
    """Yield result key index, standalone graph key and the construction data."""
    for i, (key, info) in zip(result["ids"], templates(), strict=True):
        yield i, key, info


def actual_edges(key, mask, x=0):
    """Recover real labels and virtual d. All real edges point from L to R."""
    roots, edges = decode(key)
    virtual = [[], []]
    cut = {"h": edges[0][:2], "s": edges[1][:2]}
    for a, b, h, d in edges[2:]:
        if (mask >> a ^ mask >> b) & 1:
            if h:
                tag = {2: "j", 4: "A", 8: "B"}[h]
            elif d == 3:
                tag = "k"
            else:
                tag = "x" if x in (0, number(a, b)) else "y"
            assert tag not in cut
            cut[tag] = (a, b) if mask >> a & 1 else (b, a)
        else:
            virtual[1-(mask >> a & 1)].append((a, b, d))
    return roots, cut, virtual


def compare(tmp, base):
    from math import factorial
    import hashlib
    lookup = read_keys(tmp / "allkeys.txt")
    certs, counts, end, real_chain = check_classes(tmp / "classes.txt")
    expected = (288090, 131895, 149850, 25380, 21366, 16236, 6480, 1080, 2835)
    assert tuple(counts[i] for i in range(9)) == expected
    fmt = list(map(row_format, range(9)))
    src = [bytearray() for _ in fmt]
    masks = [[] for _ in lookup]
    seen = Counter()
    orbit = Counter()
    last = [-1]*9
    theta = read_result("theta6.json.gz", base)["records"]
    for family, i, perm, cases in indexed(tmp / "indexed.txt"):
        assert i > last[family]
        last[family] = i
        group = set(cases)
        if family in (4, 5):
            assert len(group)*12 == theta[i][28]
        else:
            assert len(group) == 2
        orbit[family, len(group)] += 1
        src[family].extend(fmt[family].pack(i, *cases[0], bytes.fromhex(perm),
                                            *(j for c in cases[1:] for j in c)))
        for key, m, x in group:
            assert bool(x) == (UV[family][0] == 2)
            masks[key].append(256*m+x)
            seen[family] += 1
    del theta
    assert all(len(src[i]) == fmt[i].size*expected[i] for i in range(9))
    checksum = hashlib.sha256()
    ids, cut_count = [], Counter()
    styles, labelled, unsigned, central = Counter(), Counter(), Counter(), Counter()
    sectors = Counter()
    prefixes = Counter()
    for key, info in templates():
        idx = lookup.pop(key)
        ids.append(idx)
        predicted = cuts(info)
        assert predicted and [256*m+x for m, x in predicted] == sorted(masks[idx])
        kind = info[0]
        styles[kind] += 1
        labelled[kind] += len(predicted)
        words_here = sorted({m for m, x in predicted})
        unsigned[kind] += len(words_here)
        if kind == "C0":
            central[kind] += len({m for m, x in cuts(info, central=True)})
        checksum.update(bytes((key[0] >> 8, key[0] & 255)))
        for val in key[1:]:
            checksum.update(val.to_bytes(2, "little"))
        checksum.update(len(predicted).to_bytes(1, "little"))
        for m, x in predicted:
            checksum.update((256*m+x).to_bytes(3, "little"))
        chain = (12, *info[7], 13)
        options = set()
        for m, x in predicted:
            v = sum((m >> a ^ m >> b) & 1 for a, b in zip(chain, chain[1:]))

            nreal = 2+sum((m >> (q >> 10) ^ m >> (q >> 6 & 15)) & 1 for q in key[1:])
            u = nreal-5-v
            assert v in (0, 1) and u in (0, 1, 2) and bool(x) == (u == 2)
            cut_count[u, v] += 1
            sectors[kind, u, v] += 1
            options.add(nreal)
        prefixes[max(options)] += 1
    assert not lookup and sum(labelled.values()) == sum(seen.values()) == 1361070
    assert sum(styles.values()) == 497*270
    for uv in set(UV):
        assert cut_count[uv] == sum(seen[i] for i, q in enumerate(UV) if q == uv)
    index = {}
    for i, key in enumerate(FAMILIES):
        u, v = UV[i]
        factor = factorial(3+u+v)//factorial(u)
        index[key] = [expected[i], seen[i]//2, factor, seen[i]//2*factor]
    return dict(ids=ids, sources={k: buf.hex() for k, buf in zip(FAMILIES, src)},
                rank_mod2=20, certificates=certs, marked_ends=end, by_source=index,
                real_chain=real_chain,
                orbits=[[i, k, n] for (i, k), n in sorted(orbit.items())],
                by_style={k: [styles[k], unsigned[k], labelled[k]] for k in sorted(styles)},
                by_cut=[[k, u, v, n] for (k, u, v), n in sorted(sectors.items())],
                highest=[[k, n] for k, n in sorted(prefixes.items())],
                central=central["C0"], sha256=checksum.hexdigest())


def compute(base=RESULTS):
    WORK.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=WORK) as work:
        tmp = Path(work)
        exe = compile_exe(tmp)
        write_input(base, tmp / "in.txt")
        subprocess.run([exe, "in.txt", "indexed.txt", "allkeys.txt", "classes.txt"],
                       cwd=tmp, check=True)
        return compare(tmp, base)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS)
    cfg = parser.parse_args()
    result = compute(cfg.out)
    save_result(NAME, result, cfg.out)
    print(NAME, digest(result), result["sha256"], flush=True)


