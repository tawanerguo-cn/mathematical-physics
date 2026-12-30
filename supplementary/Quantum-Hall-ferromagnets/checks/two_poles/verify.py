"""Reproduce the finite rational inequalities for the two-pole theorem.

Run python verify.py. Only the standard library is needed. Output values ending
in 'ppm' are rounded down. All comparisons themselves use exact fractions.
"""

from fractions import Fraction as Q
from math import comb


def atan_inverse_bounds(q, n):
    # n is even. The sum ending at n-1 lies below atan(1/q).
    assert n % 2 == 0
    lo = sum(Q((-1) ** j, (2*j+1) * q ** (2*j+1)) for j in range(n))
    return lo, lo + Q(1, (2*n+1) * q ** (2*n+1))


def check_constants():
    a, b = atan_inverse_bounds(5, 8)
    c, d = atan_inverse_bounds(239, 4)
    pl, pu = 16*a - 4*d, 16*b - 4*c
    rl, ru = Q("1.41421"), Q("1.41422")
    assert rl**2 < 2 < ru**2
    assert Q("3.14159") < pl < pu < Q("3.14160")
    # L = K(1/sqrt(2)), tail bounded by the unweighted geometric sum.
    w = sum(Q(comb(2*j, j)**2, 32**j) for j in range(17))
    lo, hi = pl*w/2, pu*(w+Q(1, 2**16))/2
    assert Q("1.854") < lo < hi < Q("1.855")
    assert lo/3 > Q("0.618")
    assert pl*rl/8 > Q("0.555")
    assert Q(8, 15)*(hi + 3*pu/(8*rl)) < Q("1.434")


A, B, M = Q("0.618"), Q("0.555"), Q("1.434")
nodes = [(Q(0), B), (Q(1, 3), Q("0.646")),
         (Q(5, 8), Q("0.690")), (Q(1), Q("0.873"))]


def check_chords():
    # For the first two intervals square the two nonnegative sides twice.
    for u, h in nodes[:3]:
        gap = h*h - A*A*u
        assert gap <= 0 or gap**2 <= B**4*(1-u*u)
    for u, h in nodes[2:]:
        assert h*h <= 2*A*A*u
    # Concavity on the respective intervals deals with interior points.
    for u, h in nodes:
        assert h >= B + Q("0.21")*u


def chord_integral(n):
    out = Q(0)
    for (u, x), (v, y) in zip(nodes, nodes[1:]):
        r = (y-x)/(v-u)
        h = x-r*u
        for j in range(n+1):
            l = 2*j+1
            out += (2*(-1)**j*comb(n, j) *
                    (h*(v**l-u**l)/l + r*(v**(l+1)-u**(l+1))/(l+1)))
    return out


def coefficients():
    c, t, binom, prev, curr = Q(1), Q(1), Q(1), Q(0), Q(1)
    print(" n   lower bound for coefficient excess (ppm)")
    for n in range(1, 14):
        c *= Q((4*n+3)*(4*n+5), 16*n*n)
        t *= Q(2*n, 2*n+1)
        binom *= Q(2*n+3, 2*n)
        # Coefficient of (1-p)^(-5/2) (1-p/2)^(1/4)
        prev, curr = curr, ((12*n+7)*curr - (4*n+1)*prev)/(8*n)
        # An independent convolution, including all the negative terms.
        z = Q(1)
        direct = binom
        v = binom
        for j in range(1, n+1):
            z *= Q(4*j-5, 8*j)
            v *= Q(2*(n-j+1), 2*(n-j+1)+3)
            direct += z*v
        assert direct == curr > 0
        if n == 1:
            low = chord_integral(1)
            print(f"M1 >= {low}")
        elif n < 13:
            low = 2*B*t + Q("0.21")/(n+1)
        else:
            low = 2*B*t
        assert chord_integral(n) >= low
        ratio = c*low/(M*curr)
        assert ratio > Q(501, 500)
        print(f"{n:2}   {int(10**6*(ratio-1)):6}")
    print("n >= 13 follows by the two monotone ratio comparisons in the proof.")


if __name__ == "__main__":
    check_constants()
    check_chords()
    coefficients()
