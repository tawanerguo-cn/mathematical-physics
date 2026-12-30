"""Moving energy labels below order five and exact checks of the coalescing-pole argument."""

from pathlib import Path
from math import prod, factorial
from fractions import Fraction
from collections import Counter
import argparse

from common import RESULTS, read_result, save_result, freeze
from fan import grp


def labels(n, row):
    key = freeze(row["key"])
    e, _, loops = key
    groups, _ = grp(n, key)
    for ray in row["rays"]:
        c = ray["physical"][: len(groups) - 1] + [0]
        ords = {i: q - min(c) for g, q in zip(groups, c) for i in g}
        t = [0, 0]

        def feed(mask, h):
            other = [v for i, v in ords.items() if mask >> i & 1]
            if not other:
                return
            for a in range(2):
                if mask >> a & 1:
                    t[a] = max(t[a], h - min(other))

        for mask, d in zip(e, ray["delta"]):
            feed(mask, d)
        offset = len(e)
        for r, l, trees, terms in loops:
            v = ray["delta"][offset : offset + r]
            offset += r
            u = max(sum(v[i] for i in q) for q in trees)
            for q, mask in terms:
                feed(mask, sum(v[i] for i in q) - u)
        assert offset == len(ray["delta"])
        yield tuple(t)


def lower_labels(base):
    families = Counter()
    axes = Counter()
    for k, n, rows in [(4, m, read_result(f"fan_{m}.json.gz", base)) for m in range(4, 7)] + [
        (None, None, read_result("lower.json.gz", base))
    ]:
        for row in rows:
            kk, nn = (k, n) if k else row["id"][:2]
            if nn == 3:
                continue
            tag = f"{kk}_{nn}"
            families[tag] += 1
            for t in labels(nn, row):
                assert t == (0, 0), (tag, t)
                axes[tag] += 1
    assert sum(families[k] for k in ("3_5", "4_5", "4_6")) == 21672
    assert sum(axes[k] for k in ("3_5", "4_5", "4_6")) == 77914
    return {k: dict(families=families[k], axes=axes[k], moving=0) for k in sorted(families)}


def example():
    # Sum e^{u b L} / prod_{v!=u} ((u-v)b); the sixth position is 8b+zeta.
    x = (1, 2, 3, 4, 5, 8)
    w = [Fraction(1, prod(u - v for v in x if u != v)) for u in x]
    moments = [sum(v * t**j / factorial(j) for v, t in zip(w, x)) for j in range(7)]
    assert moments[:6] == [0, 0, 0, 0, 0, Fraction(1, 120)]
    # Restoring the zero allows degree 4: take a polynomial numerator u b-6 b.
    shifted = [sum(v * (t - 6) * t**j / factorial(j) for v, t in zip(w, x)) for j in range(6)]
    assert shifted[:5] == [0, 0, 0, 0, Fraction(1, 24)]
    assert prod(8 - t for t in x[:-1]) == 2520
    return dict(
        nodes=x,
        weights=list(map(str, w)),
        moments=list(map(str, moments)),
        zero_at_six=list(map(str, shifted)),
        divisor_at_zero=2520,
    )


def compute(base=RESULTS):
    return dict(lower=lower_labels(base), interpolation=example())


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, default=RESULTS)
    cfg = ap.parse_args()
    info = compute(cfg.out)
    save_result("closure.json", info, cfg.out)
    print(info)
