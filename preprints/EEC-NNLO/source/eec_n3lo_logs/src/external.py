"""Ultrametric shapes of angular networks and the external order scan."""

from itertools import combinations
from functools import lru_cache
from pathlib import Path
import argparse
from common import ROOT, RESULTS, save_result, read_result
import os, subprocess, sys, tempfile


@lru_cache(None)
def shapes(n, special=False):
    """Every unordered hierarchy, with a distinguished leaf if requested."""
    if n == 1:
        return ("A" if special else "x",)

    def normal_part(left, low):
        if left == 0:
            yield ""
            return
        for k in range(1, min(n - 1, left) + 1):
            for sh in shapes(k, False):
                if sh >= low:
                    for tail in normal_part(left - k, sh):
                        yield sh + tail

    if special:
        return tuple(
            "(" + sh + tail + ")"
            for k in range(1, n)
            for sh in shapes(k, True)
            for tail in normal_part(n - k, "")
        )
    return tuple("(" + tail + ")" for tail in normal_part(n, ""))


def prep(shape):
    """An inner node is recorded as the mask of its leaves; parent precedes child."""
    stack = []
    masks = []
    a = 0
    for c in shape:
        if c == "(":
            stack.append(len(masks))
            masks.append(0)
        elif c == ")":
            stack.pop()
        else:
            for j in stack:
                masks[j] |= 1 << a
            a += 1
    assert not stack and masks[0] == 2**a - 1 and all(m.bit_count() >= 2 for m in masks)
    return masks


def build(name="orders"):
    folder = ROOT / "build"
    folder.mkdir(exist_ok=True, parents=True)
    stem = name + "_scan"
    path = folder / (stem + ".exe" if sys.platform == "win32" else stem)
    source = ROOT / "src" / (name + ".cpp")
    deps = [source, ROOT / "src" / "field.hpp"]
    if name in ("pairs", "reduced_pairs"):
        deps.append(ROOT / "src" / "tree_exchange.hpp")
    if name == "recover_pairs":
        deps.append(ROOT / "src" / "grounded.cpp")
    if name in ("rings", "theta", "ring_bound"):
        deps.append(ROOT / "src" / "fibre.cpp")
    if name in ("theta", "ring_bound"):
        deps.append(ROOT / "src" / "cones.hpp")
    if name == "ring_bound":
        deps.append(ROOT / "src" / "rings.cpp")
    if not path.is_file() or max(x.stat().st_mtime_ns for x in deps) > path.stat().st_mtime_ns:
        subprocess.run([os.environ.get("CXX","g++"), "-std=c++17", "-O3", "-o", str(path), str(source)], check=True)
    return path


def launch(n, maxshapes=None):
    sh = shapes(n, True)
    if maxshapes:
        sh = sh[:maxshapes]
    prepared = [prep(x) for x in sh]
    data = f"{n} {len(sh)}\n" + "".join(" ".join(map(str, [len(q)] + q)) + "\n" for q in prepared)
    proc = subprocess.run(
        [str(build())],
        input=data,
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        check=True,
    )
    return proc.stdout, proc.stderr


def gen_external(n, raw):
    shapes0 = shapes(n, True)
    for line in raw.splitlines():
        a = list(map(int, line.split()))
        q = a[0]
        mask = prep(shapes0[q])
        x, y = a[1 : 1 + n], a[1 + n :]
        assert len(mask) == len(y)
        p = [[0] * n for i in range(n)]
        for m, k in zip(mask, y):
            for i, j in combinations([a for a in range(n) if m >> a & 1], 2):
                p[i][j] = p[j][i] = k
        yield x, p, mask, y


def canonical(n, x, p, tr):
    """Encode as rooted ordered tree of lists, only measured *roles* distinguished."""

    def get(node):
        if isinstance(node, int):
            return ("a" if node == 0 else "b" if node == tr else "l", x[node], node)
        q, items = node
        return ("t", q, tuple(sorted(map(get, items), key=strip)))

    def strip(x):
        return x[:2] if x[0] != "t" else x[:2] + (tuple(map(strip, x[2])),)

    def group(idx):
        if len(idx) == 1:
            return idx[0]
        m = min(p[i][j] for i, j in combinations(idx, 2))
        children = []
        while idx:
            j = idx[0]
            group1 = [i for i in idx if i == j or p[i][j] > m]
            idx = [i for i in idx if i != j and p[i][j] <= m]
            children.append(group(group1))
        return m, children

    t = get(group(list(range(n))))

    def flat(t):
        if t[0] != "t":
            return [t[2]] if t[0] == "l" else []
        return sum([flat(s) for s in t[2]], [])

    ix = [0, tr] + flat(t)
    return tuple(x[j] for j in ix), tuple(tuple(p[i][j] for j in ix) for i in ix)


def rank(rows):
    from common import flint_imports

    return flint_imports().fmpz_mat(rows).rank()


def max_table(n, x, p, show=False, return_rows=False):
    """True rank at maximal extension, without artificial energy ordering ties."""
    ids = {}
    nodes = []
    for i, j in combinations(range(n), 2):
        z = tuple(k for k in range(n) if k in (i, j) or p[i][k] >= p[i][j])
        if z not in nodes:
            nodes.append(z)
        ids[i, j] = n + nodes.index(z)
    h = n + len(nodes)

    def edge(i, j):
        return [int(l in (i, j, ids[min(i, j), max(i, j)])) for l in range(h)]

    def angle(i):
        return [int(l in (i, ids[0, i])) for l in range(h)]

    tab = [([int(k == i) for k in range(h)]) for i in range(n) if x[i] == 0]
    tab.extend(angle(j) for j in range(1, n) if x[j] + p[0][j] == 0)
    y = {}
    for c in combinations(range(n), 3):
        ee = list(combinations(c, 2))
        w = [x[i] + x[j] + p[i][j] for i, j in ee]
        t = [edge(*e) for e, q in zip(ee, w) if q == min(w)]
        if len(t) > 1:
            rows = [[a - b for a, b in zip(t[0], s)] for s in t[1:]]
            y[sum(1 << i for i in c)] = rows
    if return_rows:
        return tab, y, h, ids, nodes
    full = tab + sum(y.values(), [])
    if len(full) < h - 1:
        return False
    return rank(full) == h - 1


def unique1(n, data):
    a = set()
    for x, p, mask, y in gen_external(n, data):
        for i in range(1, n):
            if p[0][i] > 0 and (x[0] or x[i]):
                a.add(canonical(n, x, p, i))
    b = []
    for x, p in sorted(a):
        if max_table(n, x, p):
            b.append((x, p))
    return len(a), b


def profile_input(n, profiles):
    lines = [f"{n} {len(profiles)}"]
    for e, p in profiles:
        lines.append(" ".join(map(str, e)))
        lines.extend(" ".join(map(str, v)) for v in p)
    return "\n".join(lines) + "\n"


def ring_input(n, profiles, catalogue):
    lines = [f"{n} {len(profiles)}"]
    for x, p in profiles:
        lines.append(" ".join(map(str, x)))
        lines.extend(" ".join(map(str, v)) for v in p)
    bank = catalogue["bank"]
    lines.append(str(len(bank)))
    for k, l, u, F in bank:
        if l != 1:
            lines.append("0 0")
            continue
        assert sorted(u) == [[i] for i in range(k)] and len({tuple(v) for v, q in F}) == len(F)
        lines.append(f"{k} {len(F)}")
        lines.extend(f"{i} {j} {mask}" for (i, j), mask in F)
    levels = []
    for level in catalogue["levels"]:
        v = [[a, b] for a, b in level if all(bank[i][1] == 1 for i in b)]
        levels.append(v)
        lines.append(str(len(v)))
        lines.extend(" ".join(map(str, [len(arm), *arm, len(ls), *ls])) for arm, ls in v)
    return "\n".join(lines) + "\n", levels


def theta_input(support):
    lines = []
    groups = {}
    bank = support["bank"]
    for masks, seq in support["entries"]:
        if len(seq) != 1 or bank[seq[0]][1] != 2:
            continue
        groups.setdefault(seq[0], []).append(masks)
    order = sorted(groups)
    lines.append(str(len(order)))
    for u in order:
        k, l, trees, terms = bank[u]
        lines.append(f"{k} {len(trees)} {len(terms)} {len(groups[u])}")
        lines.extend(" ".join(map(str, x)) for x in trees)
        lines.extend(" ".join(map(str, [*p, c])) for p, c in terms)
        lines.extend(" ".join(map(str, [len(a), *a])) for a in groups[u])
    return "\n".join(lines) + "\n", groups, order


CATALOG = ROOT / "evidence" / "order5_catalog"


def tagged(data, tag):
    return [list(map(int, line.split()[1:])) for line in data if line.startswith(tag + " ")]


def run_profiles():
    out = {}
    for n in range(4, 8):
        sh = shapes(n, True)
        raw, log = launch(n)
        status = tagged(log.splitlines(), "done")
        assert len(status) == 1 and status[0][0:2] == [n, len(sh)]
        count, profiles = unique1(n, raw)
        assert len(profiles) == [0, 2, 17, 164][n - 4]
        assert status[0][-1] == len(raw.splitlines())
        out[str(n)] = dict(cpp=status[0], marked_before_rank=count, profiles=profiles)
    return out


def trees(profiles, work):
    out = {}
    for n in (5, 6, 7):
        p = profiles[str(n)]["profiles"]
        data = profile_input(n, p)
        name = work / f"paired{n}.txt"
        with name.open("w", encoding="ascii") as dest:
            subprocess.run([str(build("pairs"))], text=True, input=data, stdout=dest, check=True)
        with name.open("r", encoding="ascii") as src:
            counts = tagged(src, "S")
        assert len(counts) == len(p)
        result = subprocess.run(
            [str(build("fibre")), name.name],
            cwd=work,
            text=True,
            input=data,
            stdout=subprocess.PIPE,
            check=True,
        )
        lines = result.stdout.splitlines()
        vector = tagged(lines, "S")
        assert len(vector) == 1 and vector[0][1] == sum(s[-1] for s in counts)
        rows = sorted(tagged(lines, "X"))
        assert vector[0][-1] == len(rows) == [0, 0, 13500][n - 5]
        out[str(n)] = dict(profiles=p, matches=rows, summary=vector[0], by_profile=counts)
    return out


def ring_report(n, raw):
    lines = raw.splitlines()
    stats, rows = tagged(lines, "S"), sorted(tagged(lines, "X"))
    assert len(stats) == [4, 17][n - 5] and sum(z[-1] for z in stats) == len(rows) == [0, 6210][n - 5]
    assert len(set(map(tuple, rows))) == len(rows)
    return dict(by_profile=stats, matches=rows)


def rings(profiles, catalog):
    out = {}
    for n in (5, 6):
        p = profiles[str(n)]["profiles"]
        data, _ = ring_input(n, p, read_result(f"order5_N{n}_banks.json.gz", catalog))
        proc = subprocess.run(
            [str(build("rings"))], text=True, input=data, stdout=subprocess.PIPE, check=True
        )
        out[str(n)] = ring_report(n, proc.stdout)
    return out


def theta_report(raw):
    lines = raw.splitlines()
    stats, rows = tagged(lines, "S"), sorted(tagged(lines, "X"))
    assert len(stats) == 1 and stats[0][0] == 1031 * 15 and stats[0][-1] == len(rows)
    assert len(set(map(tuple, rows))) == len(rows)
    return dict(summary=stats[0], matches=rows)


def theta(catalog=CATALOG, jobs=1):
    from concurrent.futures import ThreadPoolExecutor, as_completed

    data, groups, seq = theta_input(read_result("order5_N5_support.json.gz", catalog))
    assert len(seq) == 1031 and sum(map(len, groups.values())) == 101443
    exe = str(build("theta"))
    if jobs <= 1:
        proc = subprocess.run([exe], text=True, input=data, stdout=subprocess.PIPE, check=True)
        return theta_report(proc.stdout)
    assert 1 <= jobs <= 32
    intervals = [(i, min(i + 10, len(seq))) for i in range(0, len(seq), 10)]

    def piece(interval):
        i, j = interval
        q = subprocess.run(
            [exe, str(i), str(j)],
            text=True,
            input=data,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            check=True,
        )
        rows = q.stdout.splitlines()
        counts = tagged(rows, "S")
        matches = tagged(rows, "X")
        assert len(counts) == 1 and counts[0][0] == (j - i) * 15
        assert len(matches) == counts[0][-1] and all(i <= w[0] < j for w in matches)
        return counts[0], matches

    summary = [0] * 7
    out = []
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        futures = [pool.submit(piece, v) for v in reversed(intervals)]
        for step, task in enumerate(as_completed(futures), 1):
            counts, matched = task.result()
            out.extend(matched)
            for i, k in enumerate(counts):
                summary[i] = max(summary[i], k) if i == 1 else summary[i] + k
            if step % 5 == 0 or step == len(intervals):
                print("theta", step, "of", len(intervals), "batches", summary, flush=True)
    assert summary[0] == len(seq) * 15 and summary[-1] == len(set(map(tuple, out))) == len(out)
    return dict(summary=summary, matches=sorted(out))


def ring_bound(profiles, catalog=CATALOG):
    ref = {}
    for n in (5, 6):
        data, _ = ring_input(
            n, profiles[str(n)]["profiles"], read_result(f"order5_N{n}_banks.json.gz", catalog)
        )
        z = subprocess.run(
            [str(build("ring_bound"))], text=True, input=data, stdout=subprocess.PIPE, check=True
        )
        lines = z.stdout.splitlines()
        ref[str(n)] = dict(summary=tagged(lines, "S")[0], blocks=tagged(lines, "C"))
    counts = [q for val in ref.values() for q in val["blocks"]]
    assert sum(v[1] for v in counts) == 9945 and sum(v[2] for v in counts) == 49674
    assert all(x == y for k, m, x, y in counts)
    return ref


def run(out=RESULTS, catalog=CATALOG, steps=("profiles", "trees", "rings", "theta"), jobs=1):
    if "profiles" in steps:
        save_result("order_profiles.json.gz", run_profiles(), out)
    if "trees" in steps or "rings" in steps:
        profiles = read_result("order_profiles.json.gz", out)
    if "trees" in steps:
        tmp = ROOT / ".tmp" / ".tmp_n3lo_logs"
        tmp.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(dir=tmp, prefix="external_") as work:
            save_result("tree_fibre.json.gz", trees(profiles, Path(work)), out)
    if "rings" in steps:
        save_result("ring_fibre.json.gz", rings(profiles, catalog), out)
        save_result("ring_bound.json", ring_bound(profiles, catalog), out)
    if "theta" in steps:
        save_result("theta_fibre.json.gz", theta(catalog, jobs), out)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, default=RESULTS)
    ap.add_argument("--catalog", type=Path, default=CATALOG)
    ap.add_argument(
        "--steps",
        nargs="+",
        choices=["profiles", "trees", "rings", "theta"],
        default=["profiles", "trees", "rings", "theta"],
    )
    ap.add_argument("--jobs", type=int, default=3)
    cfg = ap.parse_args()
    run(cfg.out, cfg.catalog, cfg.steps, cfg.jobs)
