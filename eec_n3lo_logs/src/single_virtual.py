"""Seven-real one-loop placements of a hard and a soft mark at order six."""
import argparse
import os
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations, permutations
import json
from pathlib import Path

from common import ROOT, RESULTS, digest, read_result, save_result

TEMP = ROOT / ".tmp" / ".tmp_n3lo_logs" / "single_virtual"
SEVEN = (1, 2, 3, 5, 6, 8, 9, 10, 46)
EIGHT = (15, 35, 36, 40, 41, 113)
SLOPES = (8, 9, 10, 11)
PAIRS = tuple(combinations(range(7), 2))
MASK = [tuple(k for k, (i, j) in enumerate(PAIRS) if m >> i & m >> j & 1)
        for m in range(128)]


def sizes(t):
    return [[*k, n] for k, n in sorted(t.items())]


def check_flip(bank):
    swap = bytes((x & ~3) | ((x & 1) << 1) | ((x & 2) >> 1) for x in range(128))
    assert {i for i, b in enumerate(bank["blocks"]) if b["hits"]} == {
        *SEVEN, *(i+70 for i in SEVEN), 7, 77, 133}
    for p in SEVEN:
        u, v = (bank["blocks"][p+k] for k in (0, 70))
        e, lam = bank["profiles"][p]
        pi = [1, 0, 2, 3, 4, 5, 6]
        assert bank["profiles"][p+70] == [[e[i] for i in pi],
            [[lam[i][j] for j in pi] for i in pi]]
        ids = {tuple(map(tuple, a)): i for i, a in enumerate(v["arms"])}
        lifted = []
        for a in u["arms"]:
            m = tuple(sorted(swap[x] for x in a[0]))
            if len(a) == 1:
                lifted.append(ids[m,])
            else:
                g, d = tuple(swap[x] for x in a[1]), tuple(a[2])
                if g[0] > g[-1]:
                    g, d = g[::-1], d[::-1]
                lifted.append(ids[m, g, d])
        assert sorted(lifted) == list(range(len(ids)))
        groups = {tuple(sorted(g)): i for i, g in enumerate(v["sets"])}
        images = [groups[tuple(sorted(lifted[t] for t in g))] for g in u["sets"]]
        assert sorted(images) == list(range(len(v["sets"])))
        assert sorted([images[x], images[y], *q] for x, y, *q in u["hits"]) == sorted(v["hits"])


def degrees(profile):
    e, lam = profile
    theta = [e[i]+e[j]+lam[i][j] for i, j in PAIRS]
    return [min((theta[k] for k in ks), default=-1) for ks in MASK]


def heights(arm, d):
    bridges, *cycle = arm
    values = [0] * len(PAIRS)
    def add(mask, level):
        for k in MASK[mask]:
            values[k] = max(values[k], level)
    for m in bridges:
        add(m, d[m])
    if cycle:
        groups, powers = cycle
        top = max(powers)
        for i, j in combinations(range(len(powers)), 2):
            add(sum(groups[i:j]), powers[i]+powers[j]-top)
    return bytes(values)


@lru_cache(None)
def substitute(height, a, lab):
    # Positive pivots, including the two measured columns on the lab side.
    g = [[0]*7 for _ in range(7)]
    for (i, j), value in zip(PAIRS, height):
        g[i][j] = g[j][i] = value
    t = [0]*7
    pivots = []
    for j in range(2, 7):
        keep = [0, 1, *range(j+1, 7)]
        use = keep if lab else keep[2:]
        x = a[j] + max([t[j]] + [g[j][i]-a[i] for i in use])
        pivots.append((j, x, t[j], g[j][:]))
        for i in keep:
            t[i] = max(t[i], t[j]+g[j][i]-x)
        for i, k in combinations(keep, 2):
            g[i][k] = g[k][i] = max(g[i][k], g[i][j]+g[j][k]-x)
    back = list(a)
    for j, x, t0, row in reversed(pivots):
        use = list(range(j+1, 7)) if lab else [0, 1, *range(j+1, 7)]
        back[j] = x-max([t0]+[row[i]-back[i] for i in use])
    return bytes(back), sum(v[1] for v in pivots)


def pointwise(bank):
    counts = Counter()
    distinct = Counter()
    records = {}
    for p in SEVEN:
        b = bank["blocks"][p]
        e, lam = bank["profiles"][p]
        d = degrees((e, lam))
        assert e[:2] == [0, 1] and d[127] == 0 and lam[0][1] == 1
        g = [heights(arm, d) for arm in b["arms"]]
        groups = []
        for ids in b["sets"]:
            h, = {g[j] for j in ids}
            groups.append(h)
        for il, ir, top, *q in b["hits"]:
            h = bytes(map(max, groups[il], groups[ir]))
            c = bytes([0, 1]+q[:-1])
            assert q[-1] == 1
            mapped, sx = substitute(h, c, False)
            inverse, sf = substitute(h, bytes(e), True)
            assert sx == sf == b["base"][3]
            assert (mapped == bytes(e)) == (inverse == c)
            change = tuple(j for j in range(2, 7) if e[j] != mapped[j])
            if change:
                j, = change
                assert e[j] == 0 and mapped[j] == 1
            m = 3+sx+top
            num = len(b["sets"][il])*len(b["sets"][ir])
            counts[p, m, top, -1 if not change else j] += num
            key = (m, top, h, bytes(e), c, mapped)
            if key not in records:
                records[key] = p
                distinct[p, m, top, bool(change)] += 1
    actions = []
    for pi in permutations(range(2, 7)):
        u = (0, 1)+pi
        idx = tuple(PAIRS.index(tuple(sorted((u[i], u[j])))) for i, j in PAIRS)
        actions.append((u, idx))
    wrong = {(m, top, bytes(sorted(h))) for m, top, h, e, c, mapped in records if e != mapped}
    buckets = defaultdict(set)
    for (m, top, h, e, c, mapped), p in records.items():
        if (m, top, bytes(sorted(h))) not in wrong:
            continue
        images = [(bytes(h[i] for i in idx), u) for u, idx in actions]
        norm = min(images)[0]
        for v, u in images:
            if v == norm:
                image = tuple(bytes(a[j] for j in u) for a in (e, c, mapped))
                buckets[m, top, norm].add((p, *image))
    groups = []
    for (m, top, norm), bucket in sorted(buckets.items()):
        if not any(e != mapped for p, e, c, mapped in bucket):
            continue
        changed = [[i for i in range(7) if e[i] != mapped[i]]
                   for p, e, c, mapped in bucket if e != mapped]
        forced = all(all(cur[j] == 1 for _, _, _, cur in bucket)
                     for t in changed for j in t)
        groups.append(dict(m=m, top=top, h=list(norm), forced=forced,
                           records=[[p, list(e), list(c), list(mapped)]
                                    for p, e, c, mapped in sorted(bucket)]))
    assert len(groups) == 10 and all(t["forced"] for t in groups)
    return dict(counts=sizes(counts), distinct=sizes(distinct), groups=groups)


def tables():
    for perm in permutations(range(2, 7)):
        pi = (0, 1, *perm)
        yield pi, bytes(sum(1 << pi[j] for j in range(7) if m >> j & 1) for m in range(128))


def companions(bank):
    """Place the compatible lab representative on each original virtual edge."""
    from ring7 import expand
    actions = list(tables())
    summary = Counter()
    examples = {}
    for p, target in ((9, 6), (10, 5), (46, 6)):
        b = bank["blocks"][p]
        e, lam = bank["profiles"][p]
        dst = bank["blocks"][target]
        out_e, out_lam = bank["profiles"][target]
        out_c = [0, 1]+[out_e[j]+out_lam[0][j] for j in range(2, 7)]
        d, dst_d = degrees((e, lam)), degrees((out_e, out_lam))
        ids = {tuple(map(tuple, a)): i for i, a in enumerate(dst["arms"])}
        pools = defaultdict(set)
        for x, left in enumerate(dst["sets"]):
            for index in left:
                pools[index].add(x)
        hits = {(x, y) for x, y, t, *q in dst["hits"] if t == 2 and q == out_c[2:]+[1]}

        @lru_cache(None)
        def candidates(c):
            return [(pi, table) for pi, table in actions
                    if tuple(out_c[i] for i in pi) == c and all(e[j] <= out_e[pi[j]] for j in range(7))]

        @lru_cache(None)
        def image(arm, table):
            if not all(d[x] == dst_d[table[x]] for x in arm[0]):
                return None
            br = tuple(sorted(table[x] for x in arm[0]))
            if len(arm) == 1:
                return ids.get((br,))
            g = tuple(table[m] for m in arm[1])
            t = arm[2]
            if g[0] > g[-1]:
                g, t = g[::-1], t[::-1]
            return ids.get((br, g, t))

        for row, (tree, ring, q) in enumerate(expand(b)):
            solutions = []
            c = tuple([0, 1]+q[:-1])
            for pi, table in candidates(c):
                x = image((tuple(tree),), table)
                y = image(tuple(map(tuple, ring)), table)
                if x is None or y is None:
                    continue
                if any((i, j) in hits for i in pools[x] for j in pools[y]):
                    solutions.append((pi, x, y))
            key = (p, target, len(solutions))
            assert solutions, (p, target, row, tree, ring, q)
            summary[key] += 1
            examples.setdefault(key, [row, *solutions[0]])
        candidates.cache_clear()
        image.cache_clear()
    return dict(counts=sizes(summary), examples=[[*k, *v] for k, v in sorted(examples.items())])


def write_input(base, path, bank):
    eig = read_result("single_shapes.json.gz", base)
    profiles = read_result("profiles8.json.gz", base)["8"]["profiles"]
    def line(*values):
        print(*values, file=fp)
    with path.open("w", encoding="ascii", newline="\n") as fp:
        fifth = read_result("tree_fibre.json.gz", base)["7"]
        assert fifth["profiles"][6] == bank["profiles"][6]
        rows = [r[1:11] for r in fifth["matches"] if r[0] == 6]
        line(len(rows))
        for row in rows:
            line(*row)
        for p in EIGHT:
            data = eig["by_id"][str(p)]
            e, lam = profiles[p]
            assert data["E"] == e and data["shares"] == [data["natural"]]
            assert digest(data["fibres"]) == data["fibre_digest"]
            line(8, p, data["m"], *e, *sum(lam, []), *data["natural"], len(data["fibres"]),
                 data["pairs"])
            for code in data["fibres"]:
                line(code)
        for p in SEVEN:
            b = bank["blocks"][p]
            e, lam = bank["profiles"][p]
            line(7, p, 3+b["base"][3], *e, *sum(lam, []), len(b["arms"]), len(b["sets"]),
                 len(b["hits"]), b["stats"]["pairs"])
            for arm in b["arms"]:
                line(len(arm), *(x for row in arm for x in (len(row), *row)))
            for ids in b["sets"]:
                line(len(ids), *ids)
            for hit in b["hits"]:
                line(*hit)
    return {str(i): eig["by_id"][str(i)]["fibre_digest"] for i in EIGHT}


TABLES = ("coverage", "distance", "unmatched_symmetries", "plateau", "all_groups",
          "cycle", "shape", "mark_ends", "cuts", "weighted", "fifth", "recoil",
          "plateau_sites", "tight_deleted", "other_slopes", "shared", "no_recoil", "structural")
SHAPES = {3: "Y", 4: "F", 13: "T", 23: "B", 203: "I+Y"}
MATCH = {0: "absent", 1: "topology", 3: "virtual", 11: "virtual+common", 15: "full"}
SLOTS = list(permutations(range(2, 8)))
TRUE = tuple(p for p in SEVEN if p not in (9, 10, 46))


def raw_row(block, pos):
    """Same zero-based order as ring7.expand, without expanding preceding products."""
    for l, r, top, *point in block["hits"]:
        a, b = block["sets"][l], block["sets"][r]
        if pos < len(a)*len(b):
            i, j = divmod(pos, len(b))
            return block["arms"][a[i]][0], block["arms"][b[j]], point
        pos -= len(a)*len(b)
    raise IndexError("ring row out of range")


def frame(profile, row):
    """Rebuild all 20 edges, independently evaluating the diagonal of the Green matrix."""
    e, lam = profile
    tree, (bridges, groups, d), point = row
    c = [0, 1, *point[:-1]]
    degrees7 = degrees(profile)
    h = [[0]*7 for _ in range(7)]
    hard = sum(1 << i for i in range(7) if e[i] == 0)
    edges = []
    ends = []
    def attach(m, level):
        for i in range(7):
            for j in range(7):
                if m >> i & m >> j & 1:
                    h[i][j] = max(h[i][j], level)
    def side(root, start, br, gr):
        labels = dict(zip(br, range(start, start+len(br))))
        labels[127] = root
        offset = start+len(br)
        inside = sum(gr)
        def up(m):
            q = min((x for x in labels if x != m and x & m == m), key=int.bit_count)
            if q == inside:
                return offset+next(j for j, z in enumerate(gr) if z & m == m)
            return labels[q]
        for m in br:
            edges.append((up(m), labels[m], degrees7[m], m & hard, -1))
            attach(m, degrees7[m])
        if gr:
            ring = [labels[inside], *range(offset, offset+len(gr)), labels[inside]]
            peaks = [i for i, t in enumerate(d) if t == max(d)]
            for i, level in enumerate(d):
                support = 0
                for j in peaks:
                    support |= sum(gr[min(i, j):max(i, j)]) & hard
                edges.append((ring[i], ring[i+1], level, support if max(d) else 256, -1))
                for j in range(i):
                    attach(sum(gr[j:i]), d[i]+d[j]-max(d))
        ends.append([up(1 << j) for j in range(7)])
    side(0, 2, tree, [])
    side(1, 7, bridges, groups)
    for i in range(2, 7):
        spec = c[i]+max([0]+[h[i][j]-c[j] for j in range(2, 7)])
        edges.append((ends[0][i], ends[1][i], spec, hard & (1 << i), i))
    for i in (0, 1):
        edges.append((ends[0][i], ends[1][i], -1, hard & (1 << i), i))
    assert len(edges) == 20
    return edges


def induced(edges, left, order):
    """Transport the assigned marks and return the two six-mask trees, or None."""
    if left & 3 != 1 or left.bit_count() != 7:
        return None
    at = [0]*14
    adj = [[] for _ in at]
    new = {}
    for t, (i, j, _, _, old) in enumerate(edges):
        cut = ((left >> i) ^ (left >> j)) & 1
        if t >= 18:
            if not cut or not left >> i & 1:
                return None
            q = old
        elif cut:
            if len(new) >= 6:
                return None
            q = new[t] = order[len(new)]
        else:
            adj[i].append((j, t))
            adj[j].append((i, t))
            continue
        at[i] |= 1 << q
        at[j] |= 1 << q
    if len(new) != 6:
        return None
    masks = {}
    pair = []
    for root in (0, 1):
        seen = {root}
        todo = [(root, -1, -1)]
        for v, parent, t in todo:
            for w, edge in adj[v]:
                if edge == t:
                    continue
                if w in seen:
                    return None
                seen.add(w)
                todo.append((w, v, edge))
        if len(seen) != 7:
            return None
        row = []
        for v, parent, t in todo[:0:-1]:
            masks[t] = at[v]
            row.append(at[v])
            at[parent] |= at[v]
        assert at[root] == 255
        pair.append(bytes(sorted(row)))
    return pair, masks, new


def decode(stream, offset):
    flags = stream[offset]
    k = flags >> 4
    end = offset+1+4*k
    shape, detail = stream[end:end+2]
    rows = []
    for i in range(offset+1, end, 4):
        val = int.from_bytes(stream[i:i+4], "little")
        rows.append(((val >> 24) & 127, (val >> 10) & 16383, SLOTS[val & 1023], val >> 31))
    assert bool(rows) == ((flags & 15) == 15)
    return end+2, (MATCH[flags & 15], SHAPES[shape], detail & 3, (detail >> 2) & 3,
                   detail >> 4, rows)


@lru_cache(None)
def unpacked(code):
    raw = bytes.fromhex(code)
    return raw[:10], {raw[i:i+3] for i in range(10, len(raw), 3)}


def catalog_index(shapes):
    return {i: {bytes.fromhex(a[:20]): a for a in shapes["by_id"][str(i)]["fibres"]}
            for i in EIGHT}


def check_target(p7, edges, c, record, p8, catalog):
    """Check all 18 d values, both ordered marks and common real invariants."""
    from single_shapes import delete, parent
    p, left, order, reverse = record
    e, lam = p8[p]
    c8 = [0, 1]+[e[i]+lam[0][i] for i in range(2, 8)]
    pair, masks, new = induced(edges, left, order)
    codes = sorted((delete(t, 2), parent(t, 2) ^ 2) for t in pair)
    (l, x), (r, y) = codes
    key, rows = unpacked(catalog[p][l+r])
    assert key == l+r and bytes((x, y, 0)) in rows
    corr = {0: 0, 1: 1}
    swapped = []
    diagonal = [0]*8
    for t, m in masks.items():
        bit = [i for i in range(8) if m >> i & 1]
        d = min(e[i]+e[j]+lam[i][j] for i, j in combinations(bit, 2))
        assert edges[t][2] == d
        assert bool(edges[t][3]) == any(not e[i] for i in bit)
        for i in bit:
            if i >= 2:
                diagonal[i] = max(diagonal[i], d-min(c8[j] for j in bit if j >= 2))
    for t, i in new.items():
        a, b, d, stiff, old = edges[t]
        assert d == c8[i]+diagonal[i] and bool(stiff) == (not e[i])
        if old >= 2:
            assert p7[0][old] == e[i] and c[old] == c8[i]
            corr[old] = i
            if not left >> a & 1:
                assert not stiff
                swapped.append(t)
    assert bool(swapped) == bool(reverse)
    assert all(p7[1][i][j] == lam[corr[i]][corr[j]] for i, j in combinations(corr, 2))
    orig = 1 | sum(1 << i for i in range(2, 7))
    return dict(profile=p, left=left, changed=[i for i in range(14) if (orig ^ left) >> i & 1],
                slots=list(order), reversed_edges=swapped,
                cuts=[[t, i] for t, i in new.items()], trees=[list(a) for a in pair])


def describe(p, j, record, bank, p8, catalog):
    b = bank["blocks"][p]
    row = raw_row(b, j)
    _, (_, _, d), q = row
    edges = frame(bank["profiles"][p], row)
    kind, shape, line, zero, flags, targets = record
    all_cuts = []
    fixed = {0, 1, *[v for edge in edges[-2:] for v in edge[:2]]}
    tail = [i for i in range(14) if i not in fixed]
    seed = {0, *(edge[0] for edge in edges[-2:])}
    for extra in combinations(tail, 7-len(seed)):
        left = sum(1 << i for i in (*seed, *extra))
        if induced(edges, left, SLOTS[0]):
            all_cuts.append(left)
    assert len({a[1] for a in targets}) == len(targets)
    assert all(v[1] in all_cuts for v in targets)
    return dict(profile=p, row=j, m=3+b["base"][3]+max(d), source=row, edges=edges,
                shape=shape, match=kind, line=line, zero=zero, contraction=flags,
                all_tree_cuts=sorted(all_cuts),
                targets=[check_target(bank["profiles"][p], edges, [0, 1]+q[:-1], a,
                                      p8, catalog) for a in targets])


def rows(data, p):
    """Yield (coverage, shape, recoil count, zero ends, contraction flags, target codes)."""
    stream = bytes.fromhex(data["streams"][str(p)])
    pos = 0
    while pos < len(stream):
        pos, result = decode(stream, pos)
        yield result
    assert pos == len(stream)


def lookup(p, j, base=RESULTS, data=None):
    """Recover one original labelled row and every qualifying eight-leg placement."""
    if p not in TRUE or j < 0:
        raise ValueError((p, j))
    if data is None:
        data = read_result("single_virtual.json.gz", base)
    from itertools import islice
    bank = read_result("ring7.json.gz", base)
    p8 = read_result("profiles8.json.gz", base)["8"]["profiles"]
    ix = catalog_index(read_result("single_shapes.json.gz", base))
    return describe(p, j, next(islice(rows(data, p), j, j+1)), bank, p8, ix)


def parse(base, path, bank):
    summary = {key: [] for key in TABLES}
    for line in path.read_text(encoding="ascii").splitlines():
        tag, *values = map(int, line.split())
        summary[TABLES[tag]].append(values)
    total = sum(bank["blocks"][p]["stats"]["pairs"] for p in TRUE)
    assert total == 2096595
    assert all(sum(row[-1] for row in summary[t]) == total for t in
               ("coverage", "distance", "plateau", "all_groups", "cycle", "shape", "mark_ends",
                "cuts", "recoil", "plateau_sites", "other_slopes", "structural"))
    assert sum(row[-2]*row[-1] for row in summary["weighted"]) == total
    assert all(flag in (1, 2) and target.bit_count() == flag-1
               for tags, target, flag, freq, n in summary["weighted"])
    assert all(not (other & 4) for p, t, ok, other, n in summary["other_slopes"])
    assert all((strong & 16 != 0) == (strong & 128 != 0) for p, t, strong, tags, n
               in summary["coverage"])
    assert all(k == rules for p, t, d, k, rules, n in summary["cuts"])
    raw = Path(str(path)+".bin").read_bytes()
    streams = {p: bytearray() for p in TRUE}
    numeric = Counter()
    sample = {}
    start = 0
    for p in TRUE:
        b = bank["blocks"][p]
        j = 0
        for l, r, top, *c in b["hits"]:
            rep = len(b["sets"][l])*len(b["sets"][r])
            for _ in range(rep):
                assert raw[start] == p and j == int.from_bytes(raw[start+1:start+4], "little")
                start += 4
                flags = raw[start]
                k, tag = divmod(flags, 16)
                end = start+3+4*k
                shape, detail = raw[end-2:end]
                assert shape in SHAPES and tag in MATCH and bool(k) == (tag == 15)
                numeric[p, top, tag] += 1
                streams[p] += raw[start:end]
                key = (p, top, tag, shape, detail, k)
                if key not in sample:
                    sample[key] = (j, decode(raw, start)[1])
                start = end
                j += 1
        assert j == b["stats"]["pairs"]
    assert start == len(raw)
    reported = Counter()
    for p, top, ok, tags, n in summary["coverage"]:
        reported[p, top, ok & 15] += n
    assert numeric == reported
    counts = Counter()
    for (p, t, tag), n in numeric.items():
        counts[MATCH[tag]] += n
    assert counts["full"] == 1713663
    p8 = read_result("profiles8.json.gz", base)["8"]["profiles"]
    ix = catalog_index(read_result("single_shapes.json.gz", base))
    checks = []
    for key, (j, entry) in sorted(sample.items()):
        info = describe(key[0], j, entry, bank, p8, ix)
        checks.append([*key, j, len(info["all_tree_cuts"]), digest(info)])
    return dict(summary=summary, samples=checks, counts=dict(counts),
                streams={str(p): v.hex() for p, v in streams.items()})


def compute(base=RESULTS):
    bank = read_result("ring7.json.gz", base)
    check_flip(bank)
    audit = pointwise(bank)
    audit.update(companions=companions(bank))
    TEMP.mkdir(exist_ok=True, parents=True)
    with tempfile.TemporaryDirectory(dir=TEMP) as td:
        work = Path(td)
        sources = write_input(base, work/"inputs", bank)
        exe = "compare.exe" if sys.platform == "win32" else "compare"
        env = dict(os.environ, TMPDIR=str(work), TMP=str(work), TEMP=str(work))
        subprocess.run([os.environ.get("CXX","g++"), "-std=c++17", "-O3", "-o", exe,
                        os.path.relpath(ROOT/"src"/"single_virtual.cpp", work)],
                       cwd=work, check=True, env=env)
        subprocess.run([str(work/exe), "0", "inputs", "all"], cwd=work, check=True)
        result = parse(base, work/"all", bank)
    result.update(pointwise=audit, input8=sources, input7=digest(bank),
                  order8=list(EIGHT), order7=list(TRUE), marks=["hard", "soft"])
    return result


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--base", type=Path, default=RESULTS, help="Source catalogues.")
    cli.add_argument("--out", type=Path, default=RESULTS)
    cli.add_argument("--check", action="store_true")
    cli.add_argument("--row", type=int, nargs=2, metavar=("PROFILE", "ORDINAL"))
    args = cli.parse_args()
    name = "single_virtual.json.gz"
    if args.row:
        print(json.dumps(lookup(*args.row, base=args.base, data=read_result(name, args.out)),
                         ensure_ascii=False))
    else:
        value = compute(args.base)
        if args.check:
            assert digest(value) == digest(read_result(name, args.out))
        else:
            save_result(name, value, args.out)
        print(value["counts"], len(value["samples"]), digest(value))
