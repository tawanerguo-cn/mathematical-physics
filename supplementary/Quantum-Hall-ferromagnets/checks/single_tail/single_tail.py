"""Numerical checks for the charge-one tail. No many-body diagonalization."""

import argparse
import sys
from math import e, exp, inf, log, pi, sqrt
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from check import archive, check
import mpmath as mp
import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.special import k1


BETA = sqrt(pi / 8)
U1 = 3 * pi**2 / (64 * sqrt(2))
LAMBDA = (U1 / 2)**(1/3)
RADII = np.array([.001, .05, .5, 1., 5., 30.])  # y, the scaled squared radius


def equation(u):
    """Integrate the profile and both energies backwards in t=log(y)."""
    if u == 0:
        z = quad(lambda y: -(2 + y)/(1 + y)**2, 0, 1)[0]
        z += quad(lambda y: 1/(y*(1 + y)**2), 1, inf)[0]
        return np.ones_like(RADII), 0., z

    a, c = min(1., 1/u), BETA * max(1., 1/u)
    left = -36.
    right = log(256.) if u == inf else log(1e10/a)

    def rhs(t, state):
        p, q, _, _ = state  # q=c dp/dy, not c dp/dt
        y = exp(t)
        w = (1 + a*y)**-2
        return y*q/c, w*p, -y*q*q/c, -w*p*p

    sol = solve_ivp(rhs, (right, left), [1., 0., 0., 0.], method="DOP853",
                    t_eval=np.r_[np.log(RADII[::-1]), left], rtol=2e-13, atol=1e-15)
    check(sol.success, (u, sol.message))
    norm, _, d, z = sol.y[:, -1]
    return sol.y[0, :-1][::-1]/norm, d/norm**2, z/norm**2 + left


def special(u):
    """Profile and h from special functions. Compute D from its positive series."""
    if u == 0:
        return np.ones_like(RADII), -1., 0.
    if u == inf:
        z = 2 * np.sqrt(RADII / BETA)
        return z * k1(z), log(BETA) - 2*np.euler_gamma, 1.

    a, mu = min(1., 1/u), u/BETA
    with mp.workdps(32):
        root = mp.sqrt(1 - 4*mp.mpf(mu))
        r, s = (1 + root)/2, (1 - root)/2
        prefactor = mp.gamma(1+r)*mp.gamma(1+s)
        p = [prefactor * mp.hyp2f1(r, s, 2, 1/(1+a*mp.mpf(y))) for y in RADII]
        h = -mp.log(a) + 2*mp.digamma(1) - mp.digamma(1+r) - mp.digamma(1+s)
        check(max(abs(mp.im(x)) for x in [*p, h]) < 1e-23, ("complex", u))
        profile = np.array([float(mp.re(x)) for x in p])
        h = float(mp.re(h))

    # Enclose the decreasing tail between its integrals from N+1 and N.
    N = 32768
    n = np.arange(1., N+1)
    partial = np.sum(mu*(2*n + 1)/(n*(n+1) + mu)**2)
    lower, upper = (mu/(k*(k+1) + mu) for k in (N+1, N))
    check(upper - lower < 2e-12, ("series", u))
    return profile, h, partial + (lower + upper)/2


def tail(u):
    profile, d, z = equation(u)
    expected, h, series_d = special(u)
    error = np.max(abs(profile - expected))
    check(max(error, abs(d - series_d), abs(z - (h - series_d)), abs(d+z-h)) < 1e-10,
          ("tail", u, error, d - series_d, d+z-h))
    return dict(u="inf" if u == inf else u, D_integral=d, Z_integral=z,
                h_formula=h, D_formula=series_d, profile_max_error=error, h_error=d+z-h)


def plane(tail_row):
    # Fourier integral for the unit-scale Coulomb core.
    integral = quad(lambda x: (x*k1(x))**2, 0, inf, epsabs=2e-13, epsrel=2e-13)[0]
    core = integral/(2*sqrt(2))
    C1 = (3*pi)**(4/3)/32
    check(abs(core-U1) < 1e-12 and abs(C1**3-9*LAMBDA**6) < 1e-14, "core")
    c0 = -2*log(3) + 3*(tail_row["h_formula"] - 2*log(LAMBDA))

    # cond-mat/9809267v1, Eqs. (20)-(24), at nu_FM=1.
    alpha, b = 4., 3*pi**2/128
    delta = sqrt(pi/32)*exp(-1 - 2*np.euler_gamma)
    c = (2*alpha/(3*b))*(delta/e)**1.5
    amplitude = 3*(alpha/3)**(1/3)*(b/2)**(2/3)
    check(abs(amplitude**3 / C1**3 - 2) < 1e-14, "LKS normalization")
    lks = 2*log(c) - 2*log(2) + 3
    z_only = -2*log(3) + 3*(tail_row["Z_integral"] - 2*log(LAMBDA))
    check(abs(lks-z_only) < 1e-10 and abs(c0-lks-3) < 1e-13, "LKS constant")
    return dict(beta=BETA, U1_integral=core, lambda_star=LAMBDA, C1=C1, c0=c0,
                c_LKS=c, A_LKS=amplitude, c0_LKS=lks, c0_Z_only=z_only, gap=c0-lks)


def cutoff(y):
    x = np.clip(y - .25, 0., 1.)
    return (1-x)**3 * (1 + 3*x + 6*x*x)


def orbital(m, u):
    tau = u/(m+1)
    L = log(min((m+1)*tau**(2/3), tau**(-1/3)))
    B = LAMBDA**2 * (tau*L)**(-2/3)
    a = min(1., 1/u)
    eps = B/(a*m)
    j = np.arange(m, dtype=float)
    y = j/(a*(m-j))
    chi = cutoff(y)
    ratio = chi * np.sqrt(B*(1-j/m)/(j+1))
    b = 1/np.sqrt(1+ratio**2)
    down = ratio*b
    t = down**2

    def moment_error(k):
        def integrand(x):
            p = eps*cutoff(x)**2
            return (p/(x+p))**k / (1+a*x)**2
        integral = quad(integrand, 0., 1.25, points=[.25], epsabs=2e-14, epsrel=2e-13)[0]
        return abs(np.sum(t**k) - a*m*integral)

    err1, err2 = moment_error(1), moment_error(2)
    check(max(err1, err2) <= 1 + 1e-10, ("moments", m, u, err1, err2))
    # Project J_- applied to each occupied spinor onto the next empty spinor.
    b_next = np.r_[b[1:], 1.]
    amplitude = (down*b_next*np.sqrt((j+1)*(m-j))
                 - b*np.r_[down[1:], 0.]*np.sqrt((j+2)*(m-j-1)))
    E = np.sum(amplitude**2)
    delta = np.diff(np.r_[(m-j)*chi, 0.])
    weighted = B/m*np.sum((b*b_next*delta)**2)
    grid = np.sum(np.diff(chi)**2/np.diff(y))
    unweighted = np.sum(delta**2)/m
    check(abs((E-weighted)/B) < 1e-10 and abs(a*(unweighted-1)-grid) < 1e-10,
          ("J_minus", m, u))
    check(a*(E/B-1) <= grid+1e-10 and grid <= 10/7+1e-10, ("grid", m, u))
    return dict(m=m, u=u, B=B, moment1_error=err1, moment2_error=err2,
                J_minus_scaled=a*(E/B-1), grid_integral=grid)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="regenerate and reread the tables")
    args = parser.parse_args()
    tails = [tail(u) for u in (0., .01, BETA/4, .5, 1., 4., 16., inf)]
    tables = {"tail": tails, "plane": [plane(tails[-1])],
              "orbitals": [orbital(m, u) for u in (.25, 1., 16.) for m in (512, 4096, 32768)]}
    for name, rows in tables.items():
        archive("single_tail/" + name + ".csv", rows, args.write)
