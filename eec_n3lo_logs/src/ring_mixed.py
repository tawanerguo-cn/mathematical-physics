"""Mixed-mark, unequal-slope tangent tests for the seven-particle cuts in §106c."""

import argparse
from collections import Counter
from pathlib import Path

from common import RESULTS, digest, read_result, save_result
from multiplicity7 import collect, faces, insertions, marks, split, table
from multiplicity7_tangent import differential, rank_pair, specific


def labels(g, x, p, bank):
    slope = g[0]
    M, R, a, b, Q, V = faces(g, x)
    assert R == 0 and V - Q - a - b == 1
    assert [a, b] == bank["profiles"][p][0][:2]
    assert a + 2 * b == marks(p)
    assert M + Q + sum(x[13:]) + 2 * (a + b) == slope - 1
    return M, R, a, b, Q, V


def tangents(g, x, y, vx, vy, delta):
    """The first mark is single. The missing mark increases, ruling out sign -."""
    dx = tuple(q - p for p, q in zip(x, y, strict=True))
    a, b = vx[2:4]
    c, d = vy[2:4]
    assert a + b == 1 and (c - a == 1 or d - b == 1)
    h, u, dh = differential(g, x, dx)
    for w in specific(h, x[13:], c - a, d - b, u - delta, dh):
        q = w[-1]
        dr = tuple(q * t for t in dx[:13]) + w[:5]
        k = 48 * max(map(abs, dr)) + 1
        t = tuple(k * v + r for v, r in zip(x, dr, strict=True))
        assert max(map(abs, t)) < 10000000
        U, R, A, B, Q, V = faces(g, t)
        assert R == 0 and U == k * vx[0] + q * u
        assert V - Q - A - B == k
        assert A == k * a + q * (c - a) and B == k * b + q * (d - b)
        assert U + Q + sum(t[13:]) + 2 * (A + B) == k * (g[0] - 1) + q * delta
        yield w, rank_pair(g, t)[0]


def mixed_rows(records):
    for g, data in records.items():
        for m in (8, 9, 10, 11, 14):
            if m <= g[0]:
                continue
            h = bytes([m]) + g[1:]
            other = records.get(h)
            if not other:
                continue
            for x, p in sorted(split(data)):
                for y, q in sorted(split(other)):
                    if marks(p) == marks(q):
                        continue
                    if marks(p) == 3:
                        yield h, y, q, g, x, p
                    else:
                        yield g, x, p, h, y, q


def scan(records, sizes, bank, progress=False):
    total = Counter()
    common = Counter()
    vertices = Counter()
    tests = Counter()
    survivors = Counter()
    hits = []
    examples = {}
    n = 0
    for g, x, p, h, y, q in mixed_rows(records):
        i, j = g[0], h[0]
        assert g[1:] == h[1:] and sizes[g] == sizes[h]
        a, b = marks(p), marks(q)
        assert a in (1, 2) and a != b and i != j
        key = (i, j, a, b)
        total[key] += 1
        vx, vy = labels(g, x, p, bank), labels(h, y, q, bank)
        assert x[:13] != y[:13]
        v = bytes(map(sum, zip(x, y, strict=True)))
        dim = 0
        if faces(g, v) == tuple(map(sum, zip(vx, vy, strict=True))):
            dim = rank_pair(g, v)[0]
            assert dim >= 2
            common[*key, dim] += 1
        valid = []
        ds = []
        for w, d in tangents(g, x, y, vx, vy, j - i):
            assert d >= 2
            vertices[*key, d] += 1
            ds.append(d)
            if d == 2:
                valid.append(w)
        tests[*key, len(ds)] += 1
        tag = (i, j, a, b, dim, min(ds, default=0))
        code = g + bytes([j, p, q]) + x + y
        if dim == 2:
            assert valid and any(
                all(w[k] == w[-1] * (y[k + 13] - x[k + 13]) for k in range(5))
                for w in valid
            )
        if valid:
            survivors[*key, dim, len(valid)] += 1
            hits.append([code.hex(), [list(v) for v in sorted(valid)]])
            if progress and dim != 2 and survivors[*key, dim, len(valid)] == 1:
                print("extra tangent", key, dim, list(code), valid, flush=True)
        first = examples.get(tag)
        if first is None or code < first:
            examples[tag] = code
        n += 1
        if progress and n % 20000 == 0:
            print("pairs", n, "survivors", len(hits), flush=True)
    return {
        "pairs": n,
        "groups": len(records),
        "by_pair": table(total),
        "common_dims": table(common),
        "tangent_counts": table(tests),
        "vertex_dims": table(vertices),
        "survivors": table(survivors),
        "hits": sorted(hits),
        "examples": [[*k, v.hex()] for k, v in sorted(examples.items())],
    }


def hit_summary(hits):
    """The two length changes lie on opposite sides of the cut."""
    counts = Counter()
    for code, vertices in hits:
        row = bytes.fromhex(code)
        assert len(row) == 53 and row[0] == 9 and row[14] == 11
        p, q = row[15:17]
        assert p in (2, 72) and q == 133 and vertices == [[0, 0, 0, 0, 0, 1]]
        h = 1 if p == 2 else 2
        x, y = row[17:35], row[35:53]
        assert x[13:] == y[13:]
        a, b = [i for i in range(13) if x[i] != y[i]]
        assert a < 5 <= b and y[a] == x[a] + 1 and y[b] == x[b] + 1
        assert row[a + 1] & h
        start = 5 + row[6]
        assert max(x[start:13]) == max(y[start:13]) == 2
        if b < start:
            assert row[b + 2] & h
        else:
            groups = row[start + 2 : 14]
            i = b - start
            assert h in groups[max(i - 1, 0) : i + 1]
        counts[p, int(b >= start), x[a], x[b]] += 1
    return table(counts)


def compute(base=RESULTS, progress=False):
    bank = read_result("ring7.json.gz", base)
    out = {"input": digest(bank), "tree_input": bank["one_scale"]["tree_sha256"]}
    for name in ("insertions", "true"):
        if name == "true":
            records, sizes = collect(bank, progress)
        else:
            records, sizes = insertions(base, bank)
        data = scan(records, sizes, bank, progress)
        data["hit_summary"] = hit_summary(data["hits"])
        out[name] = data
        del records, sizes
        if progress:
            print(name, data["pairs"], data["survivors"], flush=True)
    return out


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--base", type=Path, default=RESULTS)
    cli.add_argument("--out", type=Path, default=RESULTS)
    cli.add_argument("--check", action="store_true")
    cfg = cli.parse_args()
    filename = "ring_mixed.json.gz"
    result = compute(cfg.base, True)
    if cfg.check:
        assert digest(read_result(filename, cfg.out)) == digest(result)
    else:
        save_result(filename, result, cfg.out)
    print(filename, digest(result))
