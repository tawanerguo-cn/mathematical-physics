"""Exact external profiles for order six, eight real legs. No pair scan."""

import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
from math import comb
from pathlib import Path
import os
import subprocess
import sys
import time

from common import ROOT, RESULTS, digest, read_result, save_result
import external as ext


WORK = ROOT / ".tmp" / ".tmp_n3lo_logs" / "n8_profiles"
EXE = "orders8.exe" if sys.platform == "win32" else "orders8"
STATS = (
    "eligible_shapes",
    "orbits",
    "moving_orders",
    "covered",
    "connected",
    "systems",
    "search_nodes",
    "positive_kernels",
    "raw_profiles",
    "marked_choices",
)


def comparisons(shape):
    """Lexicographically order energies in consecutive identical sibling subtrees."""
    stack = []
    count = code = 0
    for pos, char in enumerate(shape):
        if char == "(":
            stack.append((pos, count, []))
            continue
        if char == ")":
            start, left, children = stack.pop()
            for (x, a), (y, b) in zip(children, children[1:]):
                if x == y:
                    assert "A" not in x and a >= 1 and 1 <= b - a <= 3
                    code |= 1 << ((b - a - 1) * 8 + a)
            if stack:
                stack[-1][2].append((shape[start : pos + 1], left))
        else:
            stack[-1][2].append((char, count))
            count += 1
    assert not stack
    return code


def check_orbits(n, stats):
    """Check all symmetry counts independently, by multiset colourings."""

    @lru_cache(None)
    def colourings(shape, k):
        if len(shape) == 1:
            return k
        children = []
        start, depth = 1, 0
        for i in range(1, len(shape) - 1):
            depth += (shape[i] == "(") - (shape[i] == ")")
            if depth == 0:
                children.append(shape[start : i + 1])
                start = i + 1
        assert start == len(shape) - 1
        value = 1
        for child, copies in Counter(children).items():
            value *= comb(colourings(child, k) + copies - 1, copies)
        return value

    def surjections(values):
        return sum(
            (-1) ** (q - k) * comb(q, k) * values[k] for q in range(2, n + 1) for k in range(q + 1)
        )

    eligible = [s for s in ext.shapes(n, True) if any(m & 1 for m in ext.prep(s)[1:])]
    assert len(eligible) == stats["eligible_shapes"]
    assert surjections([k**n for k in range(n + 1)]) == stats["weak_orders"]
    assert (
        surjections([sum(colourings(s, k) for s in eligible) for k in range(n + 1)]) == stats["orbits"]
    )


def build():
    WORK.mkdir(parents=True, exist_ok=True)
    # Keep compiler intermediates local and use only ASCII relative paths for MinGW.
    env = dict(os.environ, TEMP=".", TMP=".", TMPDIR=".")
    subprocess.run(
        [os.environ.get("CXX","g++"), "-O3", "-std=c++17", "-o", EXE, "../../../src/orders8.cpp"],
        cwd=WORK,
        env=env,
        check=True,
    )


def run_part(n, batch):
    data = [f"{n} {len(batch)}"]
    for i, shape in batch:
        masks = ext.prep(shape)
        data.append(" ".join(map(str, (i, len(masks), comparisons(shape), *masks))))
    proc = subprocess.run(
        [str(WORK / EXE)],
        cwd=WORK,
        input="\n".join(data) + "\n",
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    )
    if proc.returncode:
        raise RuntimeError((proc.returncode, proc.stderr))
    (row,) = ext.tagged(proc.stderr.splitlines(), "done")
    assert row[:2] == [n, len(batch)] and len(row) == len(STATS) + 3
    assert row[-2] == proc.stdout.count("\n")
    return row, proc.stdout


def scan(n, jobs):
    """Return JSON-compatible records in the order of external.unique1."""
    assert 4 <= n <= 8 and 1 <= jobs <= 3
    shapes = list(enumerate(ext.shapes(n, True)))
    t = time.monotonic()
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        pieces = list(pool.map(lambda i: run_part(n, shapes[i::jobs]), range(jobs)))
    rows, raw = zip(*pieces)
    assert len({row[2] for row in rows}) == 1
    stats = dict(zip(STATS, map(sum, zip(*(row[3:] for row in rows)))))
    stats.update(shapes=len(shapes), weak_orders=rows[0][2])
    check_orbits(n, stats)
    print(n, "integer search", round(time.monotonic() - t, 2), stats, flush=True)
    before, found = ext.unique1(n, "".join(raw))
    profiles = [[list(e), list(map(list, p))] for e, p in found]
    stats["marked_before_rank"] = before
    stats["accepted"] = len(profiles)
    print(
        n,
        "including exact rank",
        round(time.monotonic() - t, 2),
        before,
        len(profiles),
        digest(profiles),
        flush=True,
    )
    return dict(stats=stats, profiles=profiles, sha256=digest(profiles))


def verify_seven(jobs, base=RESULTS):
    data = scan(7, jobs)
    old = read_result("order_profiles.json.gz", base)["7"]
    assert data["profiles"] == old["profiles"] and len(data["profiles"]) == 164
    assert data["stats"]["marked_before_rank"] == old["marked_before_rank"]
    return dict(stats=data["stats"], sha256=data["sha256"])


def compute(jobs=2, base=RESULTS):
    build()
    check = verify_seven(jobs, base)
    return {"7_check": check, "8": scan(8, jobs)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, choices=(1, 2, 3), default=2)
    parser.add_argument("--out", type=Path, default=RESULTS)
    parser.add_argument("--seven-only", action="store_true")
    args = parser.parse_args()
    if args.seven_only:
        build()
        verify_seven(args.jobs)
    else:
        report = compute(args.jobs)
        save_result("profiles8.json.gz", report, args.out)
        print("saved", args.out / "profiles8.json.gz", flush=True)
