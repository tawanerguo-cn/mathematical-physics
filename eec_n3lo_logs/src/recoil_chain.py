"""Rational checks of §69 and a count of marked exchanges on profile 41."""
import argparse
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import prod
from pathlib import Path

from common import RESULTS, digest, read_result, save_result
from single_shapes import parent


def divide(poly, root):
    """Synthetic division of ascending coefficients by u-root."""
    quot = [Q(0)] * (len(poly) - 1)
    carry = poly[-1]
    for i in range(len(poly) - 2, -1, -1):
        quot[i] = carry
        carry = poly[i] + root * carry
    return carry, quot or [Q(0)]


def chains():
    checks = Counter()
    for m in range(1, 8):
        a = [1 + Q(i, 12) for i in range(m + 1)]
        for repeated in (False, True):
            b = [Q(i // 2 if repeated else i*i, 3) for i in range(m + 1)]
            for degree in range(m + 4):
                f = [Q(0)] * degree + [Q(1)]
                coeff = []
                for v in b:
                    c, f = divide(f, -v)
                    coeff.append(c)
                for j in range(m + 1):
                    value = (-b[j])**degree
                    assert value == sum(coeff[p] * prod(b[i] - b[j] for i in range(p))
                                        for p in range(j + 1))
                    checks["newton_repeated" if repeated else "newton_distinct"] += 1
                    if repeated:
                        continue
                    # Strip the common i**m*(-1)**(m-j) of the causal propagators.
                    actual = value / a[j] / prod(a[i]*(b[i]-b[j])
                                                 for i in range(m + 1) if i != j)
                    pieces = sum(coeff[p] / prod(b[i]-b[j] for i in range(p, m + 1) if i != j)
                                 for p in range(j + 1))
                    assert actual == pieces / prod(a)
                    checks["shell_and_prefactor"] += 1
            for p in range(m + 1):
                for j in range(p, m + 1):
                    signs = [1 if i < j else -1 for i in range(m + 1)]
                    times = [Q(i + 2, i + 3) * signs[i] if p <= i <= m and i != j else 0
                             for i in range(m + 1)]
                    times[j] = -sum(times)
                    theta = [sum(times[:i]) for i in range(m + 2)]
                    assert all(theta[i] == 0 for i in range(p + 1)) and theta[-1] == 0
                    assert all(theta[i] < theta[i + 1] for i in range(p, j))
                    assert all(theta[i] > theta[i + 1] for i in range(j + 1, m + 1))
                    assert sum(x * v for x, v in zip(times, b)) == sum(
                        theta[i] * (b[i - 1] - b[i]) for i in range(p + 1, m + 1))
                    checks["phase"] += 1
    return dict(sorted(checks.items()))


def source():
    """Compare the direct signed Schur complement with the two leaf formulas."""
    count = 0
    for l, r, s, sig in product((2, 3, 5), (1, 4, 7), (1, -1), (1, -1)):
        p = Q(r, l + r)
        u = p*s + (1-p)*sig
        g = (s*u/l, sig*u/r)
        incidence = (-1, 1)
        for x, y, f in ((1, 0, 0), (0, 1, 0), (0, 0, 1)):
            # One scalar Lorentz component at a time. Both arrows point from x to y.
            for i in range(2):
                row = [g[i] * (i == j) - g[i]*incidence[i]*incidence[j]*g[j]/sum(g)
                       for j in range(2)]
                assert row == [Q(s*sig, l + r)] * 2
                linear = row[0]*s*x - row[1]*sig*y + g[i]*incidence[i]*u*f/sum(g)
                assert linear == Q(sig*x-s*y, l+r) + (-s*p if i == 0 else sig*(1-p))*f
                count += 1
    return count


def exchanges(base):
    record = read_result("single_shapes.json.gz", base)["by_id"]["41"]
    assert digest(record["fibres"]) == record["fibre_digest"]
    hard = 1 | 4 | 8 | 128

    @lru_cache(None)
    def terminals(core):
        pure = [q for q in (*core, 16, 32, 64) if not q & hard]
        return [(q, parent(core, q) & hard) for q in pure
                if not any(q != y and q & y == q for y in pure)]

    sites, unmarked, ends = Counter(), Counter(), Counter()
    for entry in record["fibres"]:
        raw = bytes.fromhex(entry)
        left, right = terminals(raw[:5]), terminals(raw[5:10])
        exchange = {q for q, _ in left if q.bit_count() == 1} & {q for q, _ in right}
        if not exchange:
            continue
        hit, = exchange
        single = sorted(h for q, h in left + right if q == hit)
        star = sorted(h for q, h in left + right if q != hit)
        for j in range(10, len(raw), 3):
            left_site, right_site = raw[j:j+2]
            # The near endpoint is on the collinear hard spectator, bit 7.
            assert (left_site == 128) != (right_site == 128)
            far = right_site if left_site == 128 else left_site
            siblings = far & hard
            blocked = siblings if siblings.bit_count() == 1 else 0
            # Exclude records admitting a free recoil in the Y alone (64.5).
            available = [b for b in (4, 8) if star.count(b) == 1 and not blocked & b]
            if any(not any(x & b for x in single) for b in available):
                continue
            assert 4 in star and 8 in star
            other, = [h for h in star if h not in (4, 8)]
            # Insertion on the single exchange has this singleton as sibling.
            if far == hit:
                assert single == [4, 8]
                sites[other] += 1
            else:
                chosen = next(b for b in available if single.count(b) == 1)
                end, = [h for h in single if h != chosen]
                assert end in (1, 128, 129, 12 ^ chosen)
                unmarked[other] += 1
                ends[end] += 1
    assert sites == {1: 6480, 128: 6480, 129: 6480}
    assert unmarked == {1: 53136, 128: 53136, 129: 53136}
    assert ["source-on-I", "I", sum(sites.values())] in record["exchange"]
    assert sum(n for name, _, n in record["exchange"] if name == "scalar") == sum(unmarked.values())
    return dict(fibre_digest=record["fibre_digest"], total=sum(sites.values()),
                exchange=[4, 8], star_other={str(k): v for k, v in sorted(sites.items())},
                unmarked_total=sum(unmarked.values()),
                unmarked_star_other={str(k): v for k, v in sorted(unmarked.items())},
                unmarked_opposite_end={str(k): v for k, v in sorted(ends.items())})


def compute(base=RESULTS):
    return dict(chain_checks=chains(), source_checks=source(),
                exchanges=exchanges(base))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS)
    args = parser.parse_args()
    result = compute()
    save_result("recoil_chain.json", result, args.out)
    print(result)
