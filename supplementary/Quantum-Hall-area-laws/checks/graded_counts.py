"""Check Eqs. (2) and (10) in ../复核/分次数的多项式维数.md on the grid in Sec. 4.

The basis consists of symmetric lowest-Landau-level polynomials of total
degree J with each exponent at most L. Read-Rezayi (M=0, k=1..4) and
Haffnian (R=2) have no additional pair factors. This checks only these
finite graded dimensions, not the many-body entropy bounds.
"""

from collections import defaultdict
from functools import cache
from itertools import combinations_with_replacement, permutations
from math import comb, gcd


@cache
def rr_count(n, degree, limit, k, above=0):
    """Eq. (2): adjacent exponent values together occur at most k times."""
    if n == 0:
        return int(degree == 0)
    if not 0 <= degree <= n * limit:
        return 0
    return sum(
        rr_count(n - m, degree - m * limit, limit - 1, k, m)
        for m in range(min(n, k - above) + 1)
    )


@cache
def box(rows, width, degree):
    """Coefficient of t^degree in the rectangle partition polynomial B."""
    if rows == 0:
        return int(degree == 0)
    if not 0 <= degree <= rows * width:
        return 0
    if degree == 0:
        return 1
    # Split off a part equal to width if one occurs.
    return box(rows, width - 1, degree) + box(rows - 1, width, degree - width)


def haffnian_count(n, degree, limit):
    """Eq. (10): j pair centers and n-2j unpaired coordinates."""
    width = limit - 2 * (n - 1)
    total = 0
    for j in range(n // 2 + 1):
        excess = degree - n * (n - 1) + 2 * j
        for d in range(excess + 1):
            total += box(j, 2 * width + 4, d) * box(n - 2 * j, width, excess - d)
    return total


def collision_column(exponents, k):
    """Apply the collision map to one monomial symmetric function."""
    cluster = k + 1 if k else 3  # k=0 denotes the Haffnian.
    if len(exponents) < cluster:
        return {}
    column = defaultdict(int)
    for powers in set(permutations(exponents)):
        tail = powers[cluster:]
        # Symmetry allows one ordering of the spectators. Homogeneity
        # determines the remaining power of x from the row label.
        if tail != tuple(sorted(tail, reverse=True)):
            continue
        if k:
            # Set the first k+1 variables equal to x.
            column[tail] += 1
        else:
            # Substitute (x+u, x+v, x) and keep every term with r+s < 4.
            a, b = powers[:2]
            for r in range(min(a, 3) + 1):
                for s in range(min(b, 3 - r) + 1):
                    column[tail + (r, s)] += comb(a, r) * comb(b, s)
    return dict(column)


def add_column(column, pivots):
    """Exact column elimination over Q by integer cross multiplication."""
    while column:
        row = max(column)
        if row not in pivots:
            pivots[row] = column
            return
        pivot = pivots[row]
        a, b = column[row], pivot[row]
        reduced = {
            i: b * column.get(i, 0) - a * pivot.get(i, 0)
            for i in column.keys() | pivot.keys()
        }
        divisor = gcd(*reduced.values()) or 1
        column = {i: v // divisor for i, v in reduced.items() if v}


def check():
    checked = nonzero = 0
    for n in range(6):
        bases = [[] for _ in range(21)]
        for powers in combinations_with_replacement(range(21), n):
            degree = sum(powers)
            if degree <= 20:
                bases[degree].append(powers[::-1])
        for degree, basis in enumerate(bases):
            basis.sort()  # The largest exponent grows monotonically.
            for k in range(5):
                pivots = {}
                size = 0
                for limit in (*range(9), 20):
                    # Larger cutoffs extend the same matrix by new columns.
                    while size < len(basis) and max(basis[size], default=0) <= limit:
                        add_column(collision_column(basis[size], k), pivots)
                        size += 1
                    actual = size - len(pivots)
                    if k:
                        expected = rr_count(n, degree, limit, k)
                    else:
                        expected = haffnian_count(n, degree, limit)
                    if actual != expected:
                        model = f"Read-Rezayi k={k}" if k else "Haffnian"
                        raise AssertionError(
                            f"{model}, n={n}, J={degree}, L={limit}: "
                            f"nullity {actual}, formula {expected}"
                        )
                    checked += 1
                    nonzero += actual > 0
    print(f"{checked} graded dimensions matched, {nonzero} nonzero.")


if __name__ == "__main__":
    check()
