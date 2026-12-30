"""Exact t=1 trial quotients.  Run with -B; --write refreshes the two CSVs."""

import argparse
import csv
import io
import os
from collections import Counter
from fractions import Fraction
from functools import cache
from math import lcm
from pathlib import Path
from typing import NamedTuple

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[name] = "1"

from matrices import compare


@cache
def paths(model, n, height):
    """Words starting at height h, staying nonnegative and ending at zero."""
    if height > n:
        return ()
    if not n:
        return ("",)
    choices = [("u", 1), ("d", -1)] + ([("0", 0)] if model == "M" else [])
    return tuple(c + tail for c, step in choices if height + step >= 0
                 for tail in paths(model, n - 1, height + step))


def pairing(word):
    stack, arcs, downs = [], [], []
    for i, c in enumerate(word.lower()):
        if c == "u":
            stack.append(i)
        elif c == "d":
            if stack:
                arcs.append((stack.pop(), i))
            else:
                downs.append(i)
    assert not stack
    return arcs, downs


def words(model, n, marked):
    if not marked:
        yield from paths(model, n, 2 if model == "F" else 1)
        return
    for w in paths(model, n, 0):
        for i, j in pairing(w)[0]:
            yield w[:i] + "U" + w[i+1:j] + "D" + w[j+1:]


class State(NamedTuple):
    a: int
    total: int
    p: int                  # number of ordinary arcs
    groups: tuple           # g(A), g(B), ... or g(A), g(L), g(R)
    owner: tuple            # group of each site, -1 for special letters
    spans: tuple            # arc length at each ordinary endpoint


def state(w):
    arcs, downs = pairing(w)
    if "U" in w:
        x, y = w.index("U"), w.index("D")
        assert not downs
        arcs.remove((x, y))
        if any(i < x < y < j for i, j in arcs):
            return State(0, 1, len(arcs), (), (), ())  # off the outer layer
        intervals = [(x+1, y), (0, x), (y+1, len(w))]
    else:
        intervals = list(zip([0] + [d+1 for d in downs], downs + [len(w)]))
    g = [r-l for l, r in intervals]
    owner, spans = [-1]*len(w), [0]*len(w)
    for k, (l, r) in enumerate(intervals):
        owner[l:r] = [k]*(r-l)
    for i, j in arcs:
        assert owner[i] == owner[j] >= 0
        spans[i] = spans[j] = j-i+1
        g[owner[i]] += (j-i+1)**2
    assert sum(g) > 0
    return State(g[0], sum(g), len(arcs), tuple(g), tuple(owner), tuple(spans))


class Move(NamedTuple):
    other: str
    tag: str
    site: int
    pivot: int
    high: bool
    moving_mark: bool


def move(model, w, i):
    """One site and projector family, with transported marked endpoints."""
    width = 3 if model == "F" else 2
    t = w[i:i+width]
    z = t.lower()
    moving_mark = False
    if model == "F":
        if z in ("uud", "dud"):
            new, pivot, moving_mark = t[1:] + t[0], i, t[1:] == "UD"
        elif z in ("udu", "udd"):
            new, pivot, moving_mark = t[2] + t[:2], i+2, t[:2] == "UD"
        else:
            return None
        tag, high = w[pivot].lower(), z in ("uud", "udd")
    elif z in ("u0", "0u", "d0", "0d"):
        new, pivot = t[::-1], i + int(z[0] == "0")
        tag, high = w[pivot].lower(), z in ("u0", "0d")
    elif t in ("00", "ud"):
        new, pivot, tag, high = ("ud" if t == "00" else "00"), i, "pair", t == "ud"
    else:
        return None   # in particular, a marked peak cannot be annihilated
    return Move(w[:i] + new + w[i+width:], tag, i, pivot, high, moving_mark)


def moves(model, w):
    for i in range(len(w) - (2 if model == "F" else 1)):
        e = move(model, w, i)
        if e:
            yield e


def check_step(model, x, y, e, budget, high_budget):
    """Check the local estimates using only integer comparisons."""
    if not x.groups or not y.groups or e.moving_mark:
        assert x.a == y.a == 0
        return "off"
    k = x.owner[e.pivot]
    delta = [v-u for u, v in zip(x.groups, y.groups, strict=True)]
    jump = abs(x.a*y.total - y.a*x.total)
    if k < 0:
        b = 6 if model == "F" else 1
        assert x.total == y.total and sorted(d for d in delta if d) == [-b, b]
        assert jump <= b*x.total
        return "transfer"
    if e.tag == "pair":
        d = -4 if e.high else 4
        allowance = 12 if e.high else 4
    else:
        span = x.spans[e.pivot]
        step = (2 if model == "F" else 1) * (-1 if e.high else 1)
        assert span >= 2 and span + step >= 2
        d = (span + step)**2 - span**2
        allowance = (8 if model == "F" else 4)*span
    assert delta[k] == d and sum(bool(v) for v in delta) == 1
    assert jump == abs(d)*(x.total - x.a if k == 0 else x.a)
    assert abs(d)*x.total <= allowance*y.total
    budget[k] += allowance**2
    if e.high:
        high_budget[k] += allowance**2
    return "internal"


def sum_squares(counts, s):
    return sum((Fraction(v*s**p, d*d) for (p, d), v in counts.items()), Fraction())


def survey(model, states, colours):
    stats, norm, energy, cut = Counter(), Counter(), Counter(), Counter()
    maximum = high_ratio = 0.0
    local = {s: 0.0 for s in colours}
    for w, x in states.items():
        stats["outer"] += bool(x.groups)
        stats["support"] += x.a > 0
        if w.startswith("d") or w.endswith("u") or "UD" in w:
            assert x.a == 0
        if "UD" in w:
            stats["marked_peaks"] += 1
        norm[x.p, x.total] += x.a**2
        seen, budget, high_budget = {}, [0]*len(x.groups), [0]*len(x.groups)
        birth, ordinary, high_sum = 0.0, 0.0, 0.0
        transfers = high_transfers = 0
        for e in moves(model, w):
            v, y = e.other, states[e.other]
            back = move(model, v, e.site)
            assert back.other == w and back.tag == e.tag and back.high != e.high
            action = check_step(model, x, y, e, budget, high_budget)
            transfers += action == "transfer"
            creating = e.tag == "pair" and not e.high
            assert y.p == x.p + int(creating) - int(e.tag == "pair" and e.high)
            a, d = x.a*y.total - y.a*x.total, x.total*y.total
            maximum = max(maximum, abs(a)/d)
            if creating:
                birth += (a/d)**2
            else:
                ordinary += (a/d)**2
            if not e.high:
                continue
            high_transfers += action == "transfer"
            high_sum += (a/d)**2
            stats["edges"] += 1
            stats[action] += 1
            if bool(x.groups) != bool(y.groups):
                assert e.moving_mark and not a
                stats["layer_crossings"] += 1
            if v in seen:
                assert model == "F" and seen[v] + 1 == e.site
                assert w[e.site-1:e.site+3].lower() == "uudd"
                stats["doubles"] += 1
                stats["active_doubles"] += a != 0
            seen[v] = e.site
            if a:
                energy[x.p, d] += a*a
                if any(z.startswith("d") or z.endswith("u") for z in (w, v)):
                    cut[x.p, d] += a*a
        assert transfers <= 4 and high_transfers <= 2
        cap = 256 if model == "F" else 100
        high_cap = 128 if model == "F" else 68
        assert all(b <= cap*g for b, g in zip(budget, x.groups, strict=True))
        assert all(b <= high_cap*g for b, g in zip(high_budget, x.groups, strict=True))
        factor = x.total**3 / (x.total+x.a*(x.total-x.a))
        high_ratio = max(high_ratio, high_sum*factor)
        for s in colours:
            # Ratio to (1 + g(A)(G-g(A))/G)/G^2 for the actual incident sum.
            local[s] = max(local[s], (ordinary+s*birth)*factor)
    rows, exact = [], {}
    for s in colours:
        mass = sum_squares(norm, s)
        eng = sum_squares(energy, s)/2
        lost = sum_squares(cut, s)/2
        assert eng > 0 and mass > 0
        exact[s] = (mass, eng)
        rows.append([s, len(states)] + [stats[key] for key in
                     ("outer", "support", "edges", "doubles", "active_doubles",
                      "internal", "transfer", "off", "layer_crossings", "marked_peaks")]
                    + [maximum, high_ratio, local[s], float(mass), float(eng), float(lost), float(eng/mass)])
    return rows, exact


def table(name, header, rows, write):
    buf = io.StringIO()
    writer = csv.writer(buf, lineterminator="\n")
    writer.writerow(header.split())
    for row in rows:
        assert len(row) == len(header.split())
        writer.writerow([format(x, ".12g") if isinstance(x, float) else x for x in row])
    path = Path(__file__).with_name(name)
    if write:
        path.write_text(buf.getvalue(), encoding="utf-8", newline="")
    else:
        assert path.read_text(encoding="utf-8") == buf.getvalue(), path
    print(f"{name}: {len(rows)} rows OK")


def main():
    if not __debug__:
        raise RuntimeError("Checks require assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    results, matrix = [], []
    for model, sizes in (("F", range(4, 19, 2)), ("M", range(3, 13))):
        for n in sizes:
            graphs, refs = [], []
            for marked in (False, True):
                st = {w: state(w) for w in words(model, n, marked)}
                rows, exact = survey(model, st, (2, 3) if marked else (1, 2, 3))
                results.extend([[model, n, "mark" if marked else "down"] + row
                                + [n**3*row[-1]] for row in rows])
                graphs.append(st)
                refs.append(exact)
            for s in (2, 3):
                if (model, n, s) in {("F", 6, 2), ("F", 6, 3), ("F", 8, 2),
                                      ("M", 5, 2), ("M", 5, 3), ("M", 6, 2)}:
                    scale = lcm(*(x.total for st in graphs for x in st.values()))
                    matrix += compare(model, n, s, graphs, refs, moves, pairing, scale)
    table("moves.csv",
          "model N sector s states outer support edges doubles active_doubles internal "
          "transfer off layer_crossings marked_peaks max_jump max_high_ratio max_local_ratio "
          "norm2 energy hard_cut_energy rayleigh N3_rayleigh", results, args.write)
    table("matrix.csv",
          "model N s dim sector scale nonzero site_families max_action_error "
          "ground_overlap boundary_norm2 rayleigh_exact rayleigh", matrix, args.write)


if __name__ == "__main__":
    main()
