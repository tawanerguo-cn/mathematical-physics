"""Geometry of the five-particle, three-loop virtual sectors."""

from collections import Counter
from functools import lru_cache
from itertools import combinations, permutations, product
from pathlib import Path
from math import gcd
import argparse
import os
import subprocess
import sys
from common import ROOT, RESULTS, save_result

WORK = ROOT / ".tmp" / ".tmp_n3lo_logs" / "loops3"
ALL = 31
PAIRS = tuple(combinations(range(5), 2))


def chart(kind):
    """(1,2,j,a,b). Merged lower cases will be split if necessary."""
    n = 7 if kind == 4 else 6
    a, b, w, g, h, z = (tuple(int(i == j) for i in range(n)) for j in range(6))
    add = lambda *rows: tuple(map(sum, zip(*rows)))
    if kind < 3:
        t = g
        cls = [h, h, h]
        cls[kind] = add(h, z)
        ij = (cls[0], add(t, cls[1]), add(t, cls[2]))
        xx, yy = add(a, t), add(b, t)
        f = add(t, h, h, z)
    elif kind == 3:
        w = add(w, z)
        t = add(h, z)
        ij = (g, h, h)
        xx, yy = add(a, t), add(b, t)
        f = add(g, h)
    else:
        z2 = (0, 0, 0, 0, 0, 0, 1)
        t = add(h, w, z, z2)
        ij = (g, h, h)
        xx, yy = add(a, h, w, z2), add(b, h, w, z)
        f = add(g, h)
    bypair = [add(a, b, w), xx, a, a, yy, b, b, ij[1], ij[2], ij[0]]
    caps = {}
    for mask in range(1, 32):
        if mask.bit_count() < 2:
            continue
        unique = set(
            v for v, (i, j) in zip(bypair, PAIRS) if (mask >> i) & (mask >> j) & 1
        )
        caps[mask] = tuple(
            sorted(
                v
                for v in unique
                if not any(q != v and all(i <= j for i, j in zip(q, v)) for q in unique)
            )
        )
    return n, (a, b, w, t, f), bypair, caps


def dp(a, b):
    return sum(x * y for x, y in zip(a, b))


def solve_cuts(rays, old, wall):
    p = [(r, dp(r, wall)) for r in rays]
    if all(x >= 0 for r, x in p):
        return rays
    new = [r for r, x in p if x >= 0]
    z = {r: sum(1 << i for i, a in enumerate(old) if not dp(a, r)) for r in rays}
    for r, v in p:
        if v <= 0:
            continue
        for s, u in p:
            if u >= 0:
                continue
            m = z[r] & z[s]
            if any(m & ~z[t] == 0 for t in rays if t != r and t != s):
                continue
            w = tuple(a * v - b * u for a, b in zip(s, r))
            g = gcd(*w)
            new.append(tuple(x // g for x in w))
    return tuple(sorted(set(new)))


@lru_cache(None)
def x_faces(kind, extra=()):
    n, x, by, caps = chart(kind)
    axis = tuple(tuple(int(i == j) for i in range(n)) for j in range(n))
    faces = {axis: axis}
    for group in tuple(sorted(set(caps.values()))) + extra:
        if len(group) < 2:
            continue
        out = {}
        for src, old in faces.items():
            for v in group:
                new = src
                prev = old
                for u in group:
                    if u == v:
                        continue
                    wall = tuple(i - j for i, j in zip(u, v))
                    if not any(dp(wall, r) > 0 for r in new):
                        new = ()
                        break
                    new = solve_cuts(new, prev, wall)
                    prev += (wall,)
                if new:
                    out[new] = prev
        faces = out
    return faces


@lru_cache(None)
def x_rays(kind, extra=()):
    return sorted(set(w for ss in x_faces(kind, extra) for w in ss))


def chart_data():
    out = []
    for k in range(5):
        n, pair, _, caps = chart(k)
        rays = x_rays(k)
        out.append([k, n, len(rays)])
        for m in range(32):
            row = caps.get(m, ())
            out.append([len(row), *(i for v in row for i in v)])
        out.extend(rays)
    return "".join(" ".join(str(i) for i in row) + "\n" for row in out)


SKELETONS = {
    "K": tuple(combinations(range(4), 2)),
    "P": ((0, 1), (0, 1), (0, 3), (2, 3), (2, 3), (1, 2)),
    "T": ((0, 1), (0, 1), (0, 1)),
}


@lru_cache(None)
def actions(kind):
    """Each oriented edge maps by a permutation, with a possible reversal."""
    sk = SKELETONS[kind]
    out = []
    for p in permutations(range(max(max(e) for e in sk) + 1)):
        images = [(p[i], p[j]) for i, j in sk]
        choices = [
            [t for t, e in enumerate(sk) if e == tuple(sorted(g))] for g in images
        ]
        for target in product(*choices):
            if len(set(target)) == len(sk):
                out.append(tuple((t, g[0] > g[1]) for t, g in zip(target, images)))
    assert len(out) == {"T": 12, "P": 16, "K": 24}[kind]
    return out


def positions(kind, r):
    """Unlabelled attachment slots and one root. Each returns its stabilizer."""
    sk = SKELETONS[kind]
    # Positions are labelled from left to right along each oriented edge.
    for gaps in combinations(range(r + len(sk)), len(sk) - 1):
        cuts = (-1,) + gaps + (r + len(sk),)
        ns = tuple(t - s - 1 for s, t in zip(cuts, cuts[1:]))
        out = []
        for act in actions(kind):
            order = sorted(range(len(act)), key=lambda x: act[x][0])
            size = tuple(ns[j] for j in order)
            if size < ns:
                break
            if size != ns:
                continue
            slots = []
            for j in order:
                start = sum(ns[:j])
                seq = tuple(range(start, start + ns[j]))
                slots += seq[::-1] if act[j][1] else seq
            out.append(tuple(slots))
        else:
            for root in range(r + 1):
                if any(p[root] < root for p in out):
                    continue
                ind = lambda i: 0 if i == root else i + int(i < root)
                stabilizer = {
                    tuple([0] + [ind(p[i]) for i in range(r + 1) if i != root])
                    for p in out
                    if p[root] == root
                }
                yield ns, root, tuple(sorted(stabilizer))


def wires(kind, ns, root):
    sk = SKELETONS[kind]
    v = max(max(e) for e in sk) + 1
    first = v
    edges = []
    for (a, b), s in zip(sk, ns):
        seq = [a] + list(range(v, v + s)) + [b]
        edges.extend(zip(seq, seq[1:]))
        v += s
    rr = first + root
    return rr, edges, [i for i in range(first, v) if i != rr]


def template(kind, ns, root):
    """Store all two-forest masks on slots (a single slot may have several labels)."""
    import graphs

    rr, edges, at = wires(kind, ns, root)
    v = 1 + max(max(e) for e in edges)
    loop = len(edges) + 1 - v
    poly = []
    for size in (loop, loop + 1):
        terms = []
        for cut in combinations(range(len(edges)), size):
            rest = graphs.sep((rr, (1 << v) - 1, edges, at), cut)
            bits = sum(1 << i for i in cut)
            if size == loop and not rest:
                terms.append(bits)
            elif size > loop and len(rest) == 1 and rest[0]:
                terms.append((bits, rest[0]))
        assert terms
        poly.append(terms)
    return len(edges), loop, *poly


@lru_cache(None)
def groups(r, pair_both=True):
    low = 1 if r == 5 else 0
    return tuple(
        z
        for z in product(range(low, r + 1), repeat=5)
        if (not pair_both or (z[0] <= z[1] and z[3] <= z[4]))
        and all(i in z for i in range(1, r + 1))
        and (z.count(0) <= 2)
    )


@lru_cache(None)
def configs(sym, pair_both=True):
    r = len(sym[0]) - 1

    def canon(z, p):
        a, b, j, c, d = map(p.__getitem__, z)
        return (
            (min(a, b), max(a, b), j, min(c, d), max(c, d))
            if pair_both
            else (a, b, j, c, d)
        )

    return tuple(z for z in groups(r, pair_both) if all(canon(z, p) >= z for p in sym))


def bank(kinds):
    for kind in kinds:
        for r in range(2, 6):
            for ns, root, sym in positions(kind, r):
                cfg = configs(sym)
                if cfg:
                    yield (kind, ns, root, sym), cfg


def input_group(key, config):
    kind, ns, root, sym = key
    n, l, tree, forest = template(kind, ns, root)
    out = f"{n} {l} {len(tree)} {len(forest)} {len(config)}\n"
    out += " ".join(map(str, tree)) + "\n"
    out += "".join(f"{t} {a}\n" for t, a in forest)
    out += "".join(" ".join(map(str, row)) + "\n" for row in config)
    return out


def binary(name="loops3_cones"):
    WORK.mkdir(exist_ok=True, parents=True)
    src = ROOT / "src" / (name + ".cpp")
    dest = WORK / (name + (".exe" if sys.platform == "win32" else ""))
    deps = [src]
    if name == "loops3_product":
        deps.append(ROOT / "src" / "loops3_cones.cpp")
    if not dest.is_file() or any(
        q.stat().st_mtime_ns > dest.stat().st_mtime_ns for q in deps
    ):
        subprocess.run(
            [os.environ.get("CXX","g++"), "-std=c++17", "-O3", "-march=native", str(src), "-o", str(dest)],
            check=True,
        )
    return dest


def scan(kinds="KPT", jobs=1, product_scan=False, out_dir=RESULTS, *, fresh=False, write=True):
    from concurrent.futures import ThreadPoolExecutor, as_completed
    import hashlib

    assert 1 <= jobs <= 5
    exe = binary("loops3_product" if product_scan else "loops3_cones")
    stamp = (ROOT / "src" / "loops3_cones.cpp").read_bytes()
    if product_scan:
        stamp += (ROOT / "src" / "loops3_product.cpp").read_bytes()
    prefix = product_data() if product_scan else chart_data()
    work = WORK / ("combined" if product_scan else "single")
    work.mkdir(exist_ok=True, parents=True)
    keys = list(bank(kinds))

    def task(i):
        key, group = keys[i]
        inp = prefix + input_group(key, group)
        code = hashlib.sha256(stamp + inp.encode()).hexdigest()[:24]
        path = work / f"{key[0]}_{code}.txt"
        if fresh or not path.is_file():
            p = subprocess.run(
                [str(exe)],
                input=inp,
                text=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
            )
            if p.returncode or not p.stdout.splitlines()[-1].startswith("S 0 "):
                raise RuntimeError((key, p.returncode, p.stderr[-1000:]))
            tmp = path.with_suffix(".partial")
            tmp.write_text(p.stdout, encoding="ascii")
            tmp.replace(path)
        lines = path.read_text(encoding="ascii").splitlines()
        stats = [int(q) for q in lines[-1].split()[2:]]
        assert stats[-1] == len(lines) - 1 and stats[0] == len(group) * (
            60 if product_scan else 5
        )
        rows = []
        for line in lines[:-1]:
            sig, z, j, k, *val = line.split()
            assert sig == "R" and z == "0"
            rows.append([int(j), int(k), *[int(v) for v in val]])
        return i, stats, rows

    result = [None] * len(keys)
    sched = sorted(
        range(len(keys)), key=lambda i: (keys[i][0][0] == "T", -sum(keys[i][0][1]), i)
    )
    count = 0
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        todo = [pool.submit(task, i) for i in sched]
        for step, u in enumerate(as_completed(todo), 1):
            i, stat, rows = u.result()
            count += len(rows)
            result[i] = [stat, rows]
            if step % 25 == 0 or step == len(keys):
                print("computed", step, len(keys), "hits", count, flush=True)
    path = "loops3_combined.json.gz" if product_scan else "loops3_cones.json.gz"
    if write:
        save_result(path, dict(kinds=kinds, pieces=result), out_dir)
    return result


def cmp_chains(k):
    for idx in product(range(2 * k + 1), repeat=5):
        if not all(v in idx for v in (*range(k - 1), *range(k, 2 * k - 1))):
            continue
        left = tuple(
            sum(1 << j for j, v in enumerate(idx) if i <= v < k) for i in range(k)
        )
        right = tuple(
            sum(1 << j for j, v in enumerate(idx) if k + i <= v < 2 * k)
            for i in range(k)
        )
        if left >= right:
            continue
        yield left, right


@lru_cache(None)
def tmpforms(kind):
    n, x, z, caps = chart(kind)
    groups = set(caps.values())
    more = set()
    for k in (2, 3):
        for l, r in cmp_chains(k):
            fs = set()
            cnt = 0
            for p in permutations(range(k)):
                q = [caps.get(l[i] | r[j], ()) for i, j in enumerate(p)]
                if any(not w for w in q):
                    continue
                cnt += 1
                fs.update(tuple(map(sum, zip(*w))) for w in product(*q))
            if cnt < 2:
                continue
            lower = tuple(min(w) for w in zip(*fs))
            fs = {tuple(i - j for i, j in zip(t, lower)) for t in fs}
            fs = tuple(
                sorted(
                    v
                    for v in fs
                    if not any(u != v and all(i <= j for i, j in zip(u, v)) for u in fs)
                )
            )
            if len(fs) > 1 and fs not in groups:
                more.add(fs)
    return more


@lru_cache(None)
def cuts():
    forms = tmpforms(4)
    old = x_faces(4)
    changed = set()
    for grp in forms:
        for src in old:
            if any(all(dp(v, r) <= dp(u, r) for u in grp for r in src) for v in grp):
                continue
            changed.add(grp)
            break
    return tuple(sorted(changed))


@lru_cache(None)
def product_data():
    groups = cuts()
    ff = x_faces(4, groups)
    assert len(groups) == 6 and Counter(map(len, ff)) == {7: 56, 8: 4}
    n, x, by, caps = chart(4)
    out = [[len(ff)]]
    for poly in sorted(ff):
        d = len(poly)
        out.append([4, d, d])
        for mask in range(32):
            if mask.bit_count() < 2:
                out.append([0])
            else:
                vals = [min(dp(q, v) for q in caps[mask]) for v in poly]
                assert any([dp(q, v) for v in poly] == vals for q in caps[mask])
                out.append([1] + vals)
        out.extend(tuple(int(i == j) for i in range(d)) for j in range(d))
        out.extend(poly)
    return "".join(" ".join(map(str, row)) + "\n" for row in out)


def exterior():
    """All primitive directions of the external min-cap fans."""
    charts = []
    for kind in range(5):
        dim, forms, pairs, masks = chart(kind)
        rays = x_rays(kind)
        assert not any((v[0] or v[1]) and dp(forms[2], v) > 0 for v in rays)
        charts.append(
            dict(dim=dim, forms=forms, pairs=pairs, rays=rays, cones=len(x_faces(kind)))
        )
    extra = cuts()
    refined = x_rays(4, extra)
    assert refined == x_rays(4)
    cells = sorted(x_faces(4, extra))
    counts = [len(list(cmp_chains(i))) for i in (2, 3)]
    assert (
        counts == [660, 300]
        and len(tmpforms(4)) == 73
        and len(extra) == 6
        and len(cells) == 60
    )
    return dict(
        charts=charts,
        chain_counts=counts,
        assignment_groups=len(tmpforms(4)),
        extra=extra,
        refined_cones=cells,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS)
    parser.add_argument("--jobs", type=int, default=1, choices=range(1, 6))
    parser.add_argument("--exterior-only", action="store_true")
    parser.add_argument("--fresh", action="store_true", help="Ignore cached cone records")
    args = parser.parse_args()
    front = exterior()
    save_result("loops3_fronts.json", front, args.out)
    if not args.exterior_only:
        scan("KPT", args.jobs, False, args.out, fresh=args.fresh)
        scan("T", args.jobs, True, args.out, fresh=args.fresh)
