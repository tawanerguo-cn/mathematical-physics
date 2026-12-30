"""Enumerate all labelled rings through length 18 and check both counting formulas."""

from functools import lru_cache
from math import comb, gcd


def total(length, n):
    s = length - 2 * n
    if s < 0:
        return 0
    if s == 0:
        return 2 if n % 2 else 6
    coefficient = sum(
        comb(s, n - 2 * p) * comb(2 * s + p - 1, p)
        for p in range(n // 2 + 1)
    )
    count, remainder = divmod(length * coefficient, s)
    if remainder:
        raise ArithmeticError((length, n, remainder))
    return count


def divisors(m):
    return [h for h in range(1, m + 1) if m % h == 0]


@lru_cache(None)
def ramanujan(h, k):
    # Summing c_d(k) over all d dividing h gives the sum over all h-th roots.
    return (h if k % h == 0 else 0) - sum(
        ramanujan(d, k) for d in divisors(h) if d < h
    )


def sector_count(length, n, k):
    numerator = sum(
        (-1) ** ((h - 1) * (n // h))
        * total(length // h, n // h)
        * ramanujan(h, k)
        for h in divisors(gcd(length, n))
    )
    count, remainder = divmod(numerator, length)
    if remainder:
        raise ArithmeticError((length, n, k, remainder))
    return count


def enumerate_rings(length):
    counts = [[0] * length for _ in range(length + 1)]
    # Four copies suffice even for a one-site ring.
    repeat = sum(1 << (j * length) for j in range(4))
    for bits in range(1, 1 << length):
        repeated = bits * repeat
        if any(((repeated >> j) & 15).bit_count() > 2 for j in range(length)):
            continue
        k = sum(j for j in range(length) if (bits >> j) & 1) % length
        counts[bits.bit_count()][k] += 1
    return counts


def check(max_length=18):
    totals = sectors = 0
    for length in range(1, max_length + 1):
        counts = enumerate_rings(length)
        for n in range(1, length + 1):
            expected = total(length, n)
            if sum(counts[n]) != expected:
                raise AssertionError((length, n, sum(counts[n]), expected))
            totals += 1
            for k, actual in enumerate(counts[n]):
                expected = sector_count(length, n, k)
                if actual != expected:
                    raise AssertionError((length, n, k, actual, expected))
                sectors += 1
    print(f"L=1..{max_length}: {totals} totals and {sectors} sectors matched.")


if __name__ == "__main__":
    check()
