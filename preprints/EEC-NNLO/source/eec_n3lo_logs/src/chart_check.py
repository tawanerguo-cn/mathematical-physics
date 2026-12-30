"""Check the original angular labels against a chart-invariant recomputation.

'apply' upgrades existing first-pass vectors; it is unnecessary on a fresh run.
'check' reconstructs all previous labels without the initial files.
"""

import argparse
from common import RESULTS, ROOT, freeze, read_result, save_result, digest
import replay, lower
from fan import angular, faces, grp, effective_order
from pathlib import Path


def transform(name, rows, upgrade=False):
    details = []
    for row in rows:
        if name == "lower":
            k, n = row["id"][:2]
        else:
            k, n = 4, int(name[-1])
        if n == 3:
            continue
        key = freeze(row["key"])
        visible = effective_order(n, key)
        gap = k - visible
        if gap == 0:
            continue
        assert gap > 0
        m = len(grp(n, key)[0])
        shifts = [gap * min(v["physical"][: m - 1] + [0]) for v in row["rays"]]
        if not any(shifts):
            continue
        changed = [
            dict(v, slope=v["slope"] + s * (1 if upgrade else -1)) for v, s in zip(row["rays"], shifts)
        ]
        old, current = (row["rays"], changed) if upgrade else (changed, row["rays"])
        _, F = angular(n, key, k, stored=current)
        a = faces(old, F, n, False)
        b = faces(current, F, n, False)
        assert row["conflicts"] == (a if upgrade else b)
        assert all(1 <= x["slope"] <= visible and x["slope"] != 5 for x in current)
        assert all(x["slope"] != 5 for x in old)
        details.append(
            dict(
                id=row["id"],
                order=k,
                visible=visible,
                old=[q["slope"] for q in old],
                corrected=[q["slope"] for q in current],
                old_conflicts=a,
                new_conflicts=b,
                affected=sum(t < 0 for t in shifts),
            )
        )
        if upgrade:
            row.update(rays=current, conflicts=b)
    changes = sum(len(x["new_conflicts"]) - len(x["old_conflicts"]) for x in details)
    return dict(
        groups=len(details),
        rays=sum(x["affected"] for x in details),
        net_pairs=changes,
        details=details,
    )


def report(base=RESULTS, upgrade=False):
    out = {}
    for name in ("lower", "fan_4", "fan_5"):
        tag = name + ".json.gz"
        summ = name + "_summary.json"
        rows = read_result(tag, base)
        if upgrade:
            orig = ROOT / "evidence" / "initial_chart"
            prior = read_result(summ, base)
            assert prior["record_digest"] == digest(rows)
            if not (orig / tag).exists():
                save_result(tag, rows, orig)
                save_result(summ, prior, orig)
            assert digest(read_result(tag, orig)) == digest(rows)
        d = transform(name, rows, upgrade)
        if name != "lower":
            assert (d["groups"], d["rays"], d["net_pairs"]) == {
                "fan_4": (178, 192, 4),
                "fan_5": (223, 252, 0),
            }[name]
        else:
            assert d["rays"] == 6
        out[name] = d
        print(name, {k: v for k, v in d.items() if k != "details"})
        if upgrade:
            stats = lower.summary(rows) if name == "lower" else replay.summarize(int(name[-1]), rows)
            save_result(tag, rows, base)
            save_result(summ, stats, base)
            if name != "lower":
                n = int(name[-1])
                shards = base / "shards" / f"N{n}"
                for offset in range(0, len(rows), 256):
                    part = f"part_{offset:05d}.json.gz"
                    if (shards / part).is_file():
                        chunk = rows[offset : offset + 256]
                        initial = read_result(part, shards)
                        if chunk != initial:
                            transform(name, initial, True)
                            assert initial == chunk
                            save_result(part, chunk, shards)
    return out


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("action", choices=["apply", "check", "generate"])
    p.add_argument("--out", type=Path, default=RESULTS)
    args = p.parse_args()
    result = report(args.out, args.action == "apply")
    if args.action == "check":
        assert digest(result) == digest(read_result("chart_check.json.gz", args.out))
    else:
        save_result("chart_check.json.gz", result, args.out)
