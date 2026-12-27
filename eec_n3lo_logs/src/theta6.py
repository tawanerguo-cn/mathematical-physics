"""Indecomposable two-loop supports with six outgoing labels. Profile checkpoints."""
import argparse
import os
from pathlib import Path
import subprocess
import sys
import time
from math import gcd
from concurrent.futures import ThreadPoolExecutor
from collections import Counter
from common import ROOT, RESULTS, digest, save_result
from theta6_verify import census, verify, external_profiles

WORK = ROOT / ".tmp" / ".tmp_n3lo_logs" / "theta6"
SOURCE = ROOT / "src"
PARTS = 64
STAGE_ONE = ["theta6_stage.cpp", "theta6_cones.hpp", "theta6_fan.hpp", "theta6_family.hpp",
             "theta6_symmetry.hpp", "theta6_linear.hpp", "theta6_blocks.hpp"]
STAGE_TWO = ["theta6_filter.cpp", "theta6_orbits.hpp", "theta6_match.hpp",
             "theta6_linear.hpp", "theta6_symmetry.hpp", "theta6_blocks.hpp",
             "theta6_family.hpp", "field.hpp", "fibre.cpp"]
STAGE_THREE = ["theta6_finish.cpp", "theta6_lab.hpp", *STAGE_TWO[1:]]


def compile_code(files, name, rebuild=False):
    WORK.mkdir(parents=True, exist_ok=True)
    compiler = os.environ.get("CXX", "g++")
    flags = ["-O3", "-march=native"] if name == "first" else ["-O2"]
    code = digest([compiler, flags, [(SOURCE / f).read_text(encoding="utf-8") for f in files]])[:18]
    path = WORK / (name + "_" + code + (".exe" if sys.platform == "win32" else ""))
    if rebuild or not path.is_file():
        env = dict(os.environ, TMPDIR=".", TMP=".", TEMP=".")
        subprocess.run([compiler, "-std=c++17", *flags, "-o", path.name,
                        "../../../src/"+files[0]], cwd=WORK, env=env, check=True)
    return path


def catalogue(exe):
    data = subprocess.run([str(exe), str(PARTS)], cwd=WORK, text=True,
                          stdout=subprocess.PIPE, check=True).stdout
    kinds = {}
    for line in data.splitlines():
        op, *z = line.split()
        if op == "C":
            k, symmetry, n = map(int, z)
            kinds[k] = [symmetry, n]
        else:
            assert op == "A" and list(map(int, z)) == [103642, 15, 503784]
    assert len(kinds) == 15 and sum(x[1] for x in kinds.values()) == 503784
    return kinds


def ending(path, fields):
    if not path.is_file():
        return None
    with path.open("rb") as f:
        f.seek(max(0, path.stat().st_size-512))
        tail = f.read()
    if not tail.endswith(b"\n"):
        return None
    line = tail.splitlines()[-1].split()
    if len(line) != fields+1 or line[0] != b"S":
        return None
    return list(map(int, line[1:]))


def batch(exe, args, jobs, tasks, prefix):
    assert 1 <= jobs <= 6
    start = time.monotonic()
    print("run", exe.stem, "tasks", len(tasks), "threads", jobs, prefix, flush=True)

    def worker(i):
        assigned = tasks[i::jobs]
        if not assigned:
            return
        log = WORK / f"{prefix}worker{i}.log"
        with log.open("a", encoding="utf-8") as stream:
            subprocess.run([str(exe), *args, *map(str, assigned)],
                           cwd=WORK, stderr=stream, check=True)

    with ThreadPoolExecutor(max_workers=jobs) as pool:
        list(pool.map(worker, range(jobs)))
    print("finished", exe.stem, round(time.monotonic()-start, 2), flush=True)


def stage_one(jobs, fresh=False):
    exe = compile_code(STAGE_ONE, "first", fresh)
    kinds = catalogue(exe)
    prefix = f"{exe.stem}_{PARTS}_"
    ids = [k*PARTS+i for k in sorted(kinds) for i in range(PARTS)]
    files = {j: WORK/f"{prefix}{j}.txt" for j in ids}
    tasks = [j for j in ids if fresh or ending(files[j], 8) is None]
    batch(exe, [str(PARTS), prefix], jobs, tasks, prefix)
    records = {}
    for j, file in files.items():
        k, part = divmod(j, PARTS)
        row = ending(file, 8)
        assert row and row[:2] == [k, (kinds[k][1]+PARTS-1-part)//PARTS]
        records[j] = row
    print("cones", sum(x[2] for x in records.values()), "pinned", sum(x[-1] for x in records.values()),
          flush=True)
    return prefix, kinds, records


def stage_two(first, ids, jobs, fresh=False):
    exe = compile_code(STAGE_TWO, "second", fresh)
    prefix = f"{exe.stem}_{digest(first)[:16]}_"
    files = {j: WORK/f"{prefix}{j}.txt" for j in ids}
    tasks = [j for j in ids if fresh or ending(files[j], 11) is None]
    batch(exe, [str(PARTS), first, prefix], jobs, tasks, prefix)
    records = {}
    for j, file in files.items():
        row = ending(file, 11)
        assert row and row[0] == j
        records[j] = row
    print("chart hits", sum(x[-2] for x in records.values()),
          "local representatives", sum(x[-1] for x in records.values()), flush=True)
    return prefix, records


def stage_three(second, records, fresh=False):
    exe = compile_code(STAGE_THREE, "third", fresh)
    path = WORK / (exe.stem+"_"+digest([second, sorted(records.items())])[:18]+".txt")
    if fresh or not ending(path, 7):
        subprocess.run([str(exe), second, path.name, *map(str, sorted(records))],
                       cwd=WORK, check=True)
    return path


def read_record(row):
    # 27 label entries, top U, label multiplicity, then two variable-length lists.
    mid = 30 + row[29]
    assert mid+1+row[mid] == len(row)
    return row[:27], row[27], row[28], row[30:mid], row[mid+1:]


def slope(code, top):
    a, b, w, Q = code[:4]
    S = Q + sum(code[4:8])
    m = w + 2*(a+b) + S + top
    g = gcd(gcd(m, w), gcd(a, b))
    return m//g, a//g, b//g, w//g


def parse(path):
    records, arms, energy = [], {}, {}
    counts, profiles, angles = {}, Counter(), Counter()
    example = {}
    with path.open(encoding="ascii") as stream:
        for line in stream:
            key, *tail = line.split()
            row = list(map(int, tail))
            if key == "R":
                code, top, size, e0, e1 = read_record(row)
                assert code[0] >= code[1] >= 0 and code[0] and code[2] and code[4:6] == [0, 0]
                assert not records or code > records[-1][:27]
                kind = slope(code, top)
                flags = (True, bool(e0), bool(e1), bool(e0 and e1))
                tally = counts.setdefault(kind, [0]*8)
                for i, test in enumerate(flags):
                    if test:
                        tally[i] += 1
                        tally[i+4] += size
                if e0 and e1:
                    example.setdefault(kind, len(records))
                    profiles[tuple(code[:8])+(top,)] += 1
                    angles[code[2]] += 1
                records.append(row)
            elif key == "E":
                assert len(row) == 6 and row[-1] > 0 and row[0] not in energy
                energy[row[0]] = row[1:]
            elif key == "B":
                p = 1
                paths = []
                for _ in range(3):
                    paths.append(row[p+1:p+1+row[p]])
                    p += row[p]+1
                assert p == len(row) and row[0] not in arms
                arms[row[0]] = paths
            else:
                assert key == "S" and stream.read() == ""
                break
    assert len(row) == 7 and row[0] == len(records) and row[-1] >= 0
    assert [row[0], *row[3:6]] == [sum(c[i] for c in counts.values()) for i in range(4)]
    assert sum(angles.values()) == sum(profiles.values()) == row[5]
    assert {r[8] for r in records} == set(arms)
    vertices = [energy[i] for i in range(len(energy))]
    for item in records:
        _, _, _, e0, e1 = read_record(item)
        assert all(0 <= i < len(vertices) for i in e0+e1)
    out = dict(records=records, arms={str(i): arms[i] for i in sorted(arms)}, energies=vertices,
               final=row, heights=sorted(map(list, angles.items())),
               profiles=[[*u, v] for u, v in sorted(profiles.items())],
               slopes=[[*u, *v] for u, v in sorted(counts.items())],
               examples=[[*u, v] for u, v in sorted(example.items())])
    print("rank checks", row, "energy points", len(vertices), "skeletons", len(arms), flush=True)
    print("slopes", out["slopes"], "w", out["heights"], flush=True)
    return out


def compute(jobs=3, fresh=False):
    start = time.monotonic()
    prefix, kinds, cones = stage_one(jobs, fresh)
    second, matched = stage_two(prefix, sorted(cones), jobs, fresh)
    rows = []
    for j in sorted(cones):
        assert cones[j][-1] == matched[j][2]
        rows.append([j, *cones[j], *matched[j][1:]])
    out = parse(stage_three(second, matched, fresh))
    out.update(n=6, k=6, parts=PARTS, skeletons=103642,
               charts=[[k, *v] for k, v in sorted(kinds.items())], batches=rows, census=census())
    out["witnesses"] = verify(out)
    out.update(external_profiles(out))
    print("completed in", round(time.monotonic()-start, 2), flush=True)
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, choices=range(1, 7), default=3)
    parser.add_argument("--out", type=Path, default=RESULTS)
    parser.add_argument("--fresh", action="store_true", help="Rebuild all enumeration checkpoints.")
    opt = parser.parse_args()
    data = compute(opt.jobs, opt.fresh)
    save_result("theta6.json.gz", data, opt.out)
    print("saved", opt.out / "theta6.json.gz", digest(data))
