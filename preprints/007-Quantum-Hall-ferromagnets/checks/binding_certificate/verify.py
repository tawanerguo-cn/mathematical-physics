"""用有理数核对《双电荷束缚的显式充分条件》中的常数。"""

from fractions import Fraction as Q
from math import comb


def series_bounds(t, alternating):
    """前五项给出 arctan(t) 或 atanh(t) 的下界和上界。"""
    sign = -1 if alternating else 1
    partial = sum(sign**j * t ** (2 * j + 1) / (2 * j + 1) for j in range(5))
    sixth = t**11 / 11
    if alternating:
        return partial - sixth, partial
    return partial, partial + sixth / (1 - t**2)


def verify():
    a, b = series_bounds(Q(1, 2), True)
    c, d = series_bounds(Q(1, 3), True)
    pi_lo, pi_hi = Q("3.14"), Q(22, 7)
    assert pi_lo < 4 * (a + c) < 4 * (b + d) < pi_hi
    sqrt_lo = Q("1.414")
    assert sqrt_lo**2 < 2

    a, b = series_bounds(Q(1, 3), False)
    c, d = series_bounds(Q(1, 15), False)
    log14_lo, log14_hi = Q("2.639"), Q("2.640")
    assert log14_lo < 8 * a - 2 * d < 8 * b - 2 * c < log14_hi
    assert 8 * b < Q("2.8")
    # 6^2 > 2^5，所以 log 6 > (5/2) log 2。
    assert 5 * a > Q(3, 2)

    coeffs = [Q(comb(2 * n, n), 4**n) ** 2 for n in range(5)]
    i0 = pi_hi / 2 * (sum(coeffs[n] / 2**n for n in range(4)) + coeffs[4] / 8)
    i1 = pi_hi * (sum(n * coeffs[n] / 2**n for n in range(4)) + 5 * coeffs[4] / 8)
    assert i0 < Q("1.857") and i1 < Q("0.876")
    single, double, correction = Q("0.462"), Q("2.115"), Q("2.47")
    assert 3 * pi_lo**2 / 64 > single
    assert pi_hi / 4 * (Q("1.857") + 3 * pi_hi / (8 * sqrt_lo)) < double
    assert pi_hi / 2 * (Q("0.876") + 5 * pi_hi / (16 * sqrt_lo)) < correction

    assert 14 * single + Q(200, 14**2) * (2 * log14_lo - 1) > Q("10.833")
    assert -Q("0.017") < single + Q(800, 14**3) * (1 - log14_hi)
    assert single + Q(800, 14**3) * (1 - log14_lo) < 0
    assert single + Q(800, 15**3) * (1 - Q("2.8")) > 0
    lower = Q("10.815")
    upper = Q("21.58")
    assert Q(200, 36) * (2 * Q(3, 2) - 1) > lower
    assert Q("10.833") - Q("0.017") > lower
    assert 7 * double + correction / 7 + 100 * pi_hi / 49 < upper
    assert 2 * lower - upper == Q(1, 20)
    print("Verified Psi_2(h) - 2 Psi_1(h) < -(h/100)^(1/3)/20 for h >= 100")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O to enable the rational checks.")
    verify()
