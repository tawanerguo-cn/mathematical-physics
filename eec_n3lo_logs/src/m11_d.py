"""Exact coefficient and phase checks for §125. No graph sum is taken."""
from sympy import Poly, Rational, cancel, symbols, simplify
from near_bound import soft


def check():
    # Exponents of exp(i*pi*(...)). Subtracting a multiple of two
    # preserves the phase for every complex b and zeta.
    b, z = symbols("b zeta")
    l, r, q, p, m, j, ux, uy, ix, iy, qx, qy = symbols(
        "ell r q p m j ux uy ix iy qx qy", integer=True)
    kf, kg = 2+3*b+z+l, 1+b-l
    # D half-axis weights. The unit in wg comes from the extra rho.
    wf, wg = l+b, 1+l-b
    assert simplify(kf-2+wf-(4*b+z)-2*l) == 0
    assert simplify(kg-2+wg) == 0
    for k, w, target, sign in ((kf, wf, 4*b+z, 1), (kg, wg, 0, 0)):
        time = 2+q-k-r
        assert simplify((r+q-time+w)-target-2*(sign*l+r)) == 0
        # Three ways to do the W direction integral, including the
        # monomial sign and, on the mother, the ordered t integral.
        mu = k-2+r
        R = 1+b+j+mu
        assert simplify((1+mu+r+w)-(1+target)-2*(sign*l+r)) == 0
        assert simplify(r+j+1+R-(b-1)+w-(1+target)-2*(1+sign*l+r+j)) == 0

    # Symbols below refer to D_g + W_f. r is the unshifted explicit
    # degree in g and m the explicit degree in f, with M >= m+j.
    M = symbols("M", integer=True)
    lam = lambda h: h*b+z
    for A in (0, 1):
        B = 1-A
        dx, dy = 1+qx-A*(b+r-l), 1+qy-B*(b+r-l)
        alpha, beta = 1+b-dx+ix, 1+b-dy+iy
        chi = dx+dy+ux+uy-2*b-p-kf-M
        gamma = 1-alpha-beta-b-(kf-2+m)
        P = dx+ux-chi
        L = alpha+b+kf-2+m
        K = P+alpha-1-j
        assert simplify(chi-(qx+qy+ux+uy-p-M-r-lam(6))) == 0
        assert simplify(gamma-(1-(ix-qx)-(iy-qy)-r-m-lam(7))) == 0
        assert simplify(L-(ix-qx+m+l+A*(r-l)+lam(5+A))) == 0
        assert simplify(K-(p+M-uy-qy-j+ix-qx+r+lam(7))) == 0
        assert simplify((1-(1+B)*b/lam(7))/lam(5+A)-1/lam(7)) == 0

    # At b=0, the D- term and all but the last binomial term of
    # D+ have too few transverse powers. Test with quadratic forms
    # restricted to an affine line and with a translated centre.
    v = symbols("v")
    a1 = 5+7*(v+3)+3*(v+3)**2
    shift = 11-2*(v+3)+5*(v+3)**2
    C = a1+shift
    for k in range(1, 7):
        assert Poly(C**(k-1), v).degree() < 2*k
        assert Poly(cancel((C**k-shift**k)/a1), v).degree() < 2*k
    poly, coefficients = soft()
    T = symbols("T")
    assert sum(coefficients) == Rational(5, 48)*T
    return poly, coefficients


if __name__ == "__main__":
    print(check())

