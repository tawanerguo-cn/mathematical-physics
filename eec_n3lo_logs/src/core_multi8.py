"""Eight real legs with at least two multiscale loops in the flavour-core list."""
import argparse
from collections import Counter, defaultdict
from pathlib import Path
from itertools import combinations
import os
import subprocess
import sys

from common import ROOT, RESULTS, read_result, save_result, digest
from flavour_core import sides
from graphs import shape

WORK = ROOT / ".tmp" / ".tmp_n3lo_logs" / "core_multi8"


def convert(side, order):
    root, verts, edges, ports = side
    return root, verts, edges, tuple(ports[i] for i in order)


def roles(row):
    # Quotient only by the independent swaps of the two children at a cut bubble.
    pairs = row["bubbles"]
    children = {v: tuple(q) for q in pairs for v in q}
    representatives = defaultdict(list)
    for i, j in combinations(range(8), 2):
        same = i in children and j in children and children[i] == children[j]
        if same:
            x, y = children[i]
        else:
            x, y = (children[t][0] if t in children else t for t in (i, j))
        places = x, y
        if x in children and y not in children:
            places = y, x
        representatives[places].append([i, j])
    for (x, y), instances in sorted(representatives.items()):
        unmeasured = [q for q in pairs if not {x, y}.intersection(q)]
        order = [x, y, *(t for q in unmeasured for t in q)]
        order.extend(i for i in range(8) if i not in order)
        assert sorted(order) == list(range(8))
        yield order, len(unmeasured), instances


def graphs(data):
    cases = []
    for i, row in enumerate(data["cuts"]):
        if row["N"] != 8:
            continue
        rank = sum(v for side in row["block_sizes"] for v, k, q in side if q > 1)
        if rank < 2:
            continue
        assert rank == row["k0"]-6 and len(row["bubbles"]) >= 2
        pair = sides(data, row)
        for order, twins, instances in roles(row):
            bridges, cycles = [], []
            for side in pair:
                a, b = shape(convert(side, order))
                bridges.extend(a)
                for k, l, u, f in b:
                    assert 3 <= k <= 5 and l == 1 and len({mask for _, mask in f}) > 1
                    assert set(u) == {(j,) for j in range(k)}
                    assert len(f) == len({t for t, _ in f})
                    cycles.append([k, [[v, j, mask] for (v, j), mask in f]])
            assert len(cycles) == rank
            bridges = sorted(set(bridges) | {255})
            for h in range(twins):
                bubble = 12 << (2*h)
                assert bubble in bridges
                assert all(g & bubble in (0, bubble) for g in bridges)
                assert all(g & bubble in (0, bubble) for _, terms in cycles for _, _, g in terms)
            cases.append([i, order, twins, instances, bridges, cycles])
    assert sum(len(q[3]) for q in cases) == 165*28
    return cases


def description(cases, profiles):
    yield str(len(cases))
    for i, (_, _, twins, _, bridges, cycles) in enumerate(cases):
        yield " ".join(map(str, [i, twins, len(bridges), *bridges, len(cycles)]))
        for k, terms in cycles:
            yield " ".join(map(str, [k, len(terms), *(x for y in terms for x in y)]))
    yield str(len(profiles))
    for e, z in profiles:
        yield " ".join(map(str, [*e, *(u for row in z for u in row)]))


def build():
    WORK.mkdir(parents=True, exist_ok=True)
    src = ROOT / "src"
    code = [os.environ.get("CXX", "g++"), *(f.read_text(encoding="utf-8") for f in
            sorted(src.glob("core_multi8*.?pp"))), (src / "grounded.cpp").read_text(encoding="utf-8")]
    path = WORK / ("core"+digest(code)[:16]+(".exe" if sys.platform == "win32" else ""))
    if not path.is_file():
        env = dict(os.environ, TMP=".", TEMP=".", TMPDIR=".")
        subprocess.run([code[0], "-std=c++17", "-O2", "-o", path.name,
                        "../../../src/core_multi8.cpp"], cwd=WORK, env=env, check=True)
    return path


def prepare(base=RESULTS):
    src = read_result("flavour_core.json.gz", base)
    profiles = read_result("profiles8.json.gz", base)["8"]["profiles"]
    rows = graphs(src)
    print("graphs",len(rows),"unmarked pairs",dict(Counter(row[2] for row in rows)),flush=True)
    WORK.mkdir(parents=True, exist_ok=True)
    content = "\n".join(description(rows, profiles))+"\n"
    source = WORK/("base"+digest(content)[:16]+".txt")
    if not source.exists() or source.read_text(encoding="ascii") != content:
        source.write_text(content, encoding="ascii")
    return rows, profiles, source


def run(base=RESULTS, jobs=3, fresh=False):
    from concurrent.futures import ThreadPoolExecutor
    rows, profiles, source = prepare(base)
    exe = build()
    total = len(profiles)
    assert total == 2589 and 1 <= jobs <= 4

    def worker(j):
        path = WORK / f"{exe.stem}_{source.stem}_{jobs}_{j}.txt"
        last = j + jobs*((total-1-j)//jobs)
        valid = False
        if path.exists():
            with path.open("rb") as f:
                f.seek(max(0, path.stat().st_size-256))
                tail = f.read()
            valid = tail.endswith(b"\n") and tail.splitlines()[-1].startswith(f"S {last} ".encode("ascii"))
        if fresh or not valid:
            with source.open("rb") as f, path.with_suffix(".log").open("w") as log:
                subprocess.run([str(exe), path.name, str(j), str(total), str(jobs)],
                               cwd=WORK, stdin=f, stderr=log, check=True)
        return path

    stats, lab, fractions, hits = {}, [], [], []
    with ThreadPoolExecutor(jobs) as pool:
        for path in pool.map(worker, range(jobs)):
            with path.open(encoding="ascii") as stream:
                for record in stream:
                    op, *raw = record.split()
                    x = [int(i) for i in raw]
                    if op == "S":
                        assert x[0] not in stats and len(x) == 16
                        stats[x[0]] = x[1:]
                    elif op == "L":
                        lab.append(x)
                    else:
                        assert op in ("F", "X")
                        fractions.append(x)
                        if op == "X":
                            hits.append(x)
    assert sorted(stats) == list(range(total))
    groups = [[i, *stats[i]] for i in range(total)]
    totals = [sum(row) for row in zip(*(g[1:] for g in groups))]
    assert len(lab) == totals[9] and len(hits) == totals[-1] and totals[4] == 2554
    assert len(fractions) == totals[-2] == len({tuple(x) for x in fractions})
    assert len({tuple(x) for x in lab}) == len(lab)
    assert len({tuple(x) for x in hits}) == len(hits)
    print("totals", totals, flush=True)
    return dict(cases=rows, stats=groups, totals=totals, lab=sorted(lab),
                fractions=sorted(fractions), matches=sorted(hits),
                profiles_digest=digest(profiles))


def compute(base=RESULTS, jobs=3, fresh=False):
    from core_multi8_verify import verify
    out = run(base, jobs, fresh)
    out["source_digest"] = digest(read_result("flavour_core.json.gz", base))
    out["verify"] = verify(out, base)
    assert out["totals"] == [1036612, 40552, 1816, 60, 2554, 51688832,
                              1148738, 19229612, 15590131, 3770, 2224, 7300,
                              2064, 2020, 0]
    print("cross-check", {k: v for k, v in out["verify"].items() if k != "witnesses"}, flush=True)
    return out


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--base", type=Path, default=RESULTS)
    cli.add_argument("--out", type=Path, default=RESULTS)
    cli.add_argument("--jobs", type=int, default=3, choices=range(1, 5))
    cli.add_argument("--fresh", action="store_true", help="ignore completed worker files")
    args = cli.parse_args()
    result = compute(args.base, args.jobs, args.fresh)
    save_result("core_multi8.json.gz", result, args.out)
    print("sha256", digest(result))


