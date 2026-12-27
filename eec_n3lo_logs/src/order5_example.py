"""All 29 connected cuts of the specified r=3 example, not the full order-five graph list."""

from chain import topology
from graphs import shape, simple, combine, canonicalkey
from itertools import product
from fan import angular, faces, triples
from collections import Counter


def allcuts(r=3):
    l, rgt, hard, y, graph, vs = topology(r, True)
    V = sorted(vs)

    def K(i):
        return V.index(i)

    for f in product(range(2), repeat=len(vs) - 4):
        L = {"L", "D"} | {i for i, t in zip(sorted(vs - {"L", "D", "E", "R"}), f) if t}
        R = vs - L
        sides = []
        ok = True
        for P, root in [(L, "L"), (R, "R")]:
            e = []
            legs = []
            for a, b, o in graph:
                if a in P and b in P:
                    e.append((K(a), K(b)))
                if (a in P) != (b in P):
                    legs.append(K(a if a in P else b))
            seen = {K(root)}
            for _ in range(len(P)):
                for i, j in e:
                    if i in seen or j in seen:
                        seen.update((i, j))
            if len(seen) != len(P):
                ok = False
                break
            n = len(legs)
            if n < 3:
                ok = False
                break
            h = shape((K(root), sum(1 << K(t) for t in P), tuple(e), tuple(legs)))
            if not h:
                ok = False
                break
            sides.append(canonicalkey(simple(n, *h)))
        if ok:
            yield n, "".join(str(t) for t in f), combine(*sides)


from common import RESULTS, save_result, read_result, digest, freeze
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed
import time, argparse


def evaluate(row, saved=None):
    n, word, key = row
    if n == 3:
        rays, F = triples(key, 5)
    elif saved is not None:
        rays, F = angular(n, key, 5, stored=saved)
    else:
        from reduced import reduced

        proposals, stats = reduced(n, key)
        rays, F = angular(n, key, 5, proposed=proposals)
    same = []
    try:
        conflicts = faces(rays, F, n, False)
    except AssertionError:
        # Report, rather than silently accepting, any conflict without the simple order witness.
        conflicts = None
    for i, r in enumerate(rays):
        if r["slope"] > 5 or max(r["delta"], default=0) > 1:
            same.append(i)
    return dict(n=n, word=word, key=key, rays=rays, conflicts=conflicts, marked=same)


def generate(base=RESULTS, jobs=3, resume=True):
    data = list(allcuts())
    assert len(data) == 29 and len(set(x[1] for x in data)) == 29
    partial = base / "shards" / "order5_example"
    stamp = time.perf_counter()

    def process(case):
        n, word, key = case
        name = word + ".json.gz"
        if resume and (partial / name).is_file():
            prev = read_result(name, partial)
            v = evaluate(case, prev["rays"])
            assert digest(v) == digest(prev)
        else:
            v = evaluate(case)
            save_result(name, v, partial)
        return v

    rows = []
    failed = []
    seq = sorted(data, key=lambda item: (item[0], item[1]))
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        tasks = {pool.submit(process, r): r[:2] for r in seq}
        for t in as_completed(tasks):
            try:
                row = t.result()
                rows.append(row)
                print(
                    row["n"],
                    row["word"],
                    [q["slope"] for q in row["rays"]],
                    row["marked"],
                    None if row["conflicts"] is None else len(row["conflicts"]),
                    round(time.perf_counter() - stamp, 1),
                    flush=True,
                )
            except Exception as e:
                fail = tasks[t], repr(e)
                print("Failure", fail, flush=True)
                failed.append(fail)
    if failed:
        raise RuntimeError(failed)
    rows.sort(key=lambda r: r["word"])
    save_result("order5_example.json.gz", rows, base)
    return rows


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    p.add_argument("--jobs", type=int, default=3)
    p.add_argument("--resume", action="store_true")
    args = p.parse_args()
    generate(args.out, args.jobs, args.resume)
