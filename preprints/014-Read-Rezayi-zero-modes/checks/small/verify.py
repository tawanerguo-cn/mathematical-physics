"""Check a rational 44-row contact minor modulo 73. Python standard library."""

from itertools import combinations, permutations
from math import comb, prod

P = 73
INDICES = (*range(39), 47, 53, 57, 63, 67)
SLATERS = tuple(combinations(range(8), 4))
SIGNS = tuple((s, (-1) ** sum(i > j for i, j in combinations(s, 2)))
              for s in permutations(range(4)))


def multiples():
    """[n](0,1) on y^2 = x^3 - x + 1, using chords through (0,1)."""
    x, y = 0, 1
    points = [(x, y)]
    for n in range(1, 32):
        slope = -pow(2, -1, P) if n == 1 else (y - 1) * pow(x, -1, P)
        x = (slope**2 - x) % P
        y = (-1 - slope * x) % P
        points.append((x, y))
    if len(set(points)) != 32 or any((y*y - x**3 + x - 1) % P for x, y in points):
        raise ArithmeticError("Expected 32 distinct points on the curve")
    return points


def jets(x, y):
    """Rows [t^h] of (1, X, X^2, X^3, X^4, Y, XY, X^2 Y), X = x+t."""
    inv = pow(2 * y, -1, P)
    a = (3*x*x - 1) * inv % P
    b = (3*x - a*a) * inv % P
    c = (1 - 2*a*b) * inv % P
    coeff_y = (y, a, b, c)
    powers = [[comb(j, h) * x**(j-h) % P if h <= j else 0
               for j in range(5)] for h in range(4)]
    return [powers[h] + [sum(powers[h-i][j] * coeff_y[i] for i in range(h+1)) % P
                         for j in range(3)] for h in range(4)]


def slater(rows, cols):
    return sum(sign * prod(rows[i][cols[s[i]]] for i in range(4))
               for s, sign in SIGNS) % P


def determinant(matrix):
    """Eliminate below each pivot without scaling rows."""
    a = [row[:] for row in matrix]
    n = len(a)
    if n != 44 or any(len(row) != n for row in a):
        raise ValueError("Expected a 44 by 44 matrix")
    det = 1
    for i in range(n):
        pivot = next((j for j in range(i, n) if a[j][i]), None)
        if pivot is None:
            return 0
        if pivot != i:
            a[i], a[pivot] = a[pivot], a[i]
            det = -det
        det = det * a[i][i] % P
        inv = pow(a[i][i], -1, P)
        for j in range(i + 1, n):
            factor = a[j][i] * inv % P
            a[j] = [(u - factor*v) % P for u, v in zip(a[j], a[i])]
    return det


def main():
    table = [jets(x, y) for x, y in multiples()]
    # First 32 four-body contacts. Then pin three particles, varying the fourth.
    rows = table + [table[i][:3] + table[j][:1] for i in range(4) for j in range(4, 7)]
    minor = [[slater(row, SLATERS[col]) for col in INDICES] for row in rows]
    result = determinant(minor)
    if result != 13:
        raise ArithmeticError(f"Unexpected determinant {result}")
    print(f"44 x 44 minor: det = {result} (mod {P})")


if __name__ == "__main__":
    main()
