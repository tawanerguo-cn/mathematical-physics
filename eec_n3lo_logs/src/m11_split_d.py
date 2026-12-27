"""Small exact and numerical checks of §136. Run python -B src/m11_split_d.py."""
from itertools import product
from math import comb
import mpmath as mp
import sympy as sp


def hard_cuts():
    B, D, u, C, H, X, h = sp.symbols("B D u C H X h")
    for j in range(8):
        # Polynomial divided difference of the three hard cuts.
        phi = (2 + 3*u)**j
        diff = (phi.subs(u, 0)/(B*D)-phi.subs(u, -B)/(B*(D-B))
                + phi.subs(u, -D)/(D*(D-B)))
        assert sp.cancel(diff).is_polynomial(B, D)
        # D- middle cut relative to its standard leaf.
        middle = -phi.subs(u, -H)/(X*H*(C-h*H))
        rem = sp.cancel(middle+phi.subs(u, 0)/(X*C*H))
        assert sp.denom(rem).subs(H, 0) != 0
    assert sp.cancel(1/(H*(H+C*X))-(1/H-1/(H+C*X))/(C*X)) == 0
    return 8


def affine_exponents():
    b, z, p, qx, qy, M, m, n, ux, uy, ex, ey, j = sp.symbols(
        "b z p qx qy M m n ux uy ex ey j")
    for D, A in product((0, 1), repeat=2):
        # D=0 means D_f, D=1 means D_g. A=1 means the same arm.
        d = (-1+2*b-z) if D else (1+z)
        w = 2*b-d
        pd, pw = d+n, w+m
        dx, dy = 1+qx-A*pd, 1+qy-(1-A)*pd
        alpha, beta = 1+b-dx+qx+ex, 1+b-dy+qy+ey
        E = 1+w+M
        chi = dx+dy+ux+uy-2*b-p-E
        P, Q = dx+ux-chi, dy+uy-chi
        na, nb = p+M-ux-qx-m, p+M-uy-qy-m-j
        gamma = 1-alpha-beta-b-(pw-1)
        L = 1-beta-gamma
        K = P+alpha-1-j
        assert sp.expand(chi-(1+qx+qy+ux+uy-p-M-n-4*b)) == 0
        assert sp.expand(gamma-(2-m-n-ex-ey-5*b)) == 0
        assert sp.expand(P-(pw+(1-A)*pd+2*b+nb+j)) == 0
        assert sp.expand(Q-(pw+A*pd+2*b+na)) == 0
        assert sp.expand(K-(m+n+ex+nb-1+5*b)) == 0
        assert sp.expand(L-(pw+A*pd+ex-1+2*b)) == 0
        if not A:
            H = pw+j+b
            assert sp.expand(P-H+L-K) == 0
            assert sp.expand(E-H+L-(E+alpha-1-j)) == 0
    return 4


def check_close(x, y, tol="1e-28"):
    assert abs(x-y) < mp.mpf(tol)*max(1, abs(x), abs(y)), (x, y)


def phases():
    # Compare both boundary values in (136.5) by splitting at the zero.
    G, B, e = mp.gamma, mp.beta, mp.expjpi
    b, p = mp.mpf("0.21"), mp.mpf("0.37")
    for eps, omega in product((-1, 1), repeat=2):
        if eps == omega:
            direct = e((b-1)*(1-omega)/2)*B(p, 1-p-b)
        else:
            direct = (e((b-1)*(1-omega)/2)*B(p, b)
                      + e((b-1)*(1-eps)/2)*B(1-p-b, b))
        check_close(direct, e(-p*(1-eps)/2+(p+b-1)*(1-omega)/2)
                    * G(p)*G(1-p-b)/G(1-b))
    # (136.9), (136.13), including the sign of the sine quotient.
    for a, w, n, d, eD in product((0, 2), ("0.17", "0.43"), (0, 1), (0, 1), (0, 1)):
        x = mp.mpc("-0.41", w)
        K = G(a+b)*G(-x)*G(b-x)*G(1+x-b)/G(a+2*b-x)
        Q = 4*mp.pi**2*e(b)*G(a+b)/(G(1+x)*G(a+2*b-x))
        c = (e(2*x), e(2*(b-x)))
        check_close(K*(1-c[0])*(1-c[1]), Q)
        dd = (1+x, -1+2*b-x)[d]
        alpha = b+dd+n+eD
        check_close(K*(1-c[1-d])*(c[d]*e(-alpha)-e(alpha)),
                    Q*(-1)**(n+eD)*mp.sinpi((1+d)*b)/mp.sinpi(dd-d*b))
    return 36


def contacts():
    G, B, e = mp.gamma, mp.beta, mp.expjpi
    b = mp.mpf("1e-18")
    z = -2j*mp.pi/b
    for n in range(6):
        f = G(1+n)*G(-b-n)*B(b, 1+b+n)*(1-e(2*b))
        check_close(f/z, (-1)**(n+1), "1e-15")
        # Fixed side eps of D_f cancels after the energy integral.
        for eps in (-1, 1):
            ph = eps**(n-1)*e(-(1+n)*(1-eps)/2)
            check_close(ph, 1)
    for a in range(1, 7):
        for n in range(1, a+1):
            g = G(b+n)*G(1-2*b-n)*B(a+b, 1-b-n)*(1-e(4*b))
            check_close(g/z, comb(a-1, n-1), "1e-15")
    zero = G(b)*G(1-2*b)*B(b, 1-b)*(1-e(4*b))
    crossing = G(1-b)/b*G(b)*(1-e(2*b))
    check_close((zero-crossing)/z, 1, "1e-15")
    return 28


def mixed():
    # (136.19), D_f on B, W_g on A. Take m=2, all e_i=n_i=j=0,
    # D0=1. Barnes' first lemma gives Gamma(2)^4/Gamma(4) = 1/6.
    G = mp.gamma
    for mf, t in product((0, 1, 2), ("0.5", "1.5")):
        z = mp.mpc(t, "0.36")
        w = 2-z
        kernel = (G(z)**2*G(w-1)*G(w)*mp.beta(z, w)
                  /(G(z-mf)*G(1-z+mf)))
        check_close(kernel, (-1)**mf*(G(z)*G(w))**2)

    # Use the reflection formula to evaluate the product, well away
    # from the apparent removable singularity at p_f=1.
    for x in (mp.mpf("0.5"), mp.mpf("1.5")):
        def vertical(t):
            z = mp.mpc(x, t)
            return mp.re(((1-z)*mp.pi/mp.sinpi(z))**2)/mp.pi
        integral = mp.quad(vertical, [0, 1, 4, 16])
        check_close(integral, mp.mpf(1)/6)
    return "1/6"


def check():
    with mp.workdps(55):
        return dict(hard=hard_cuts(), shifts=affine_exponents(),
                    phases=phases(), contacts=contacts(), mixed=mixed())


if __name__ == "__main__":
    print(check())

