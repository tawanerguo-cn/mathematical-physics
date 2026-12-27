"""Generate or independently recheck the angular certificates, one final-state multiplicity at a time."""

import argparse, time
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from common import RESULTS, from_log, freeze, save_result, read_result, digest
from graphs import twosides, virtual_pairs
from fan import certify, angular, faces, effective_order, grp

NCASES = {3: [3804, 2909], 4: [4159, 1795], 5: [10916], 6: [10225]}
VIRTUAL = [([3783, 569, 1125, 1957], 205), ([2698, 1487, 1433, 401], 282)]


def reference(n):
    if n == 3:
        return None
    tags = from_log(f"all{n}vc", f"RES{n}1")
    rows = {(u, i): (sorted(slopes), sorted(pairs)) for u, i, slopes, pairs in tags}
    assert len(rows) == len(tags) == sum(NCASES[n])
    return rows


def original_labels(n, row):
    """Undo just the initial chart convention for comparison with the archived run."""
    rays = row["rays"]
    key = freeze(row["key"])
    gap = 4 - effective_order(n, key) if n >= 4 else 0
    if not gap:
        return rays, row["conflicts"]
    m = len(grp(n, key)[0])
    old = [dict(r, slope=r["slope"] - gap * min(r["physical"][: m - 1] + [0])) for r in rays]
    if old == rays:
        return rays, row["conflicts"]
    _, F = angular(n, key, stored=rays)
    return old, faces(old, F, n, False)


def compare_initial(n, row, ref):
    if ref is None:
        return
    old, previous = original_labels(n, row)
    ss = sorted(r["slope"] for r in old)
    cs = sorted(old[a]["slope"] for a, b, face, m in previous)
    u, i = row["id"]
    assert (ss, cs) == ref[u, i], (n, u, i, ss, cs, ref[u, i])


def summarize(n, records):
    lookup = reference(n)
    parts = Counter()
    totals = Counter()
    ctot = Counter()
    slopes = Counter()
    conflicts = Counter()
    exceptional = []
    widths = Counter()
    # Check the original graph-family-specific outputs, without trusting their counts.
    for it in records:
        u, i = it["id"]
        assert i == parts[u] and 0 <= u < len(NCASES[n])
        parts[u] += 1
        R = it["rays"]
        assert len(R) > 0
        ss = [q["slope"] for q in R]
        assert min(ss) >= 1 and max(ss) <= (4 if n == 3 else 5)
        if 5 in ss:
            exceptional.append([u, i, ss.count(5)])
        cs = []
        for a, b, face, m in it["conflicts"]:
            assert a < b and m in face and a in face and b in face
            assert ss[m] < ss[a] == ss[b]
            cs.append(ss[a])
        compare_initial(n, it, lookup)
        totals.update((u, s) for s in ss)
        ctot[u] += len(cs)
        widths.update(q["w"] for q in R)
        slopes.update(ss)
        conflicts.update(cs)
    assert [parts[i] for i in range(len(NCASES[n]))] == NCASES[n]
    if n == 3:
        for i, (want, num) in enumerate(VIRTUAL):
            assert [totals[i, j] for j in range(1, 5)] == want and ctot[i] == num
    assert len(exceptional) == {3: 0, 4: 39, 5: 106, 6: 109}[n]
    assert slopes[5] == {3: 0, 4: 39, 5: 111, 6: 117}[n]
    return dict(
        particles=n,
        families=len(records),
        parts=dict(parts),
        slopes=dict(slopes),
        widths=dict(widths),
        pairs=dict(conflicts),
        exceptional_count=len(exceptional),
        exceptional=exceptional,
        record_digest=digest(records),
    )


def check_row(n, entry):
    key = freeze(entry["key"])
    data = certify(key, n, stored=entry["rays"])
    assert data["rays"] == entry["rays"] and data["conflicts"] == entry["conflicts"]
    return entry


def construct(n, jobs, base, resume=False):
    t = time.perf_counter()
    groups = virtual_pairs() if n == 3 else twosides(n)
    assert [len(rows) for rows in groups.values()] == NCASES[n]
    cases = [(u, i, key) for u, g in sorted(groups.items()) for i, key in enumerate(g)]
    ref = reference(n)

    def run(args):
        u, i, key = args
        try:
            row = dict(id=[u, i], key=key, **certify(key, n))
            compare_initial(n, row, ref)
            return row
        except Exception as exc:
            raise RuntimeError((n, u, i, key)) from exc

    # Persist each complete block of certificates before calculating the next.
    steps = 256
    data = []
    progress = base / "shards" / f"N{n}"
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        for offset in range(0, len(cases), steps):
            sub = cases[offset : offset + steps]
            name = f"part_{offset:05d}.json.gz"
            if resume and (progress / name).is_file():
                block = read_result(name, progress)
                assert [(x["id"][0], x["id"][1], freeze(x["key"])) for x in block] == sub
                for x in block:
                    check_row(n, x)
            else:
                block = list(pool.map(run, sub))
                save_result(name, block, progress)
            data.extend(block)
            print(f"N={n} {len(data)}/{len(cases)} elapsed {time.perf_counter() - t:.1f}s", flush=True)
    summary = summarize(n, data)
    save_result(f"fan_{n}.json.gz", data, base)
    save_result(f"fan_{n}_summary.json", summary, base)
    print(
        n,
        summary["families"],
        summary["slopes"],
        summary["pairs"],
        summary["record_digest"],
        flush=True,
    )


def check(n, base=RESULTS, ranks=False, regenerate=False):
    data = read_result(f"fan_{n}.json.gz", base)
    summary = summarize(n, data)
    assert digest(summary) == digest(read_result(f"fan_{n}_summary.json", base))
    if regenerate:
        T = virtual_pairs() if n == 3 else twosides(n)
        for x in data:
            u, i = x["id"]
            assert T[u][i] == freeze(x["key"])
    if ranks:
        for x in data:
            check_row(n, x)
    print(n, summary["families"], summary["slopes"], summary["pairs"], flush=True)
    return summary


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("generate", "check", "ranks", "catalog"))
    parser.add_argument("N", type=int, choices=range(3, 7))
    parser.add_argument("--jobs", type=int, default=4)
    parser.add_argument("--out", type=Path, default=RESULTS)
    parser.add_argument("--resume", action="store_true")
    args = parser.parse_args()
    if args.action == "generate":
        construct(args.N, args.jobs, args.out, args.resume)
    else:
        check(args.N, args.out, args.action == "ranks", args.action == "catalog")
