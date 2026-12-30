"""Coulomb energy and magnetization of a one-hole Slater family. Python 3.10+, NumPy."""

import argparse
import sys
from math import atanh, comb, sqrt
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from check import ATOL, archive, check, coulomb  # limits BLAS threads before NumPy
import numpy as np
from numpy.polynomial.legendre import leggauss, legvander


SIZES = (1, 2, 4, 8, 16, 32, 64, 128, 256, 512, 1024)
SHAPES = (1., 1/2, 1/4, 1/9)
FIELDS = (0., 0.1, 0.25, 0.5, 1., 2., 4., 8., 16.)
R_MAX = 0.96
errors = {}


def compare(name, a, b, tol=ATOL):
    err = float(np.max(np.abs(a - b)))
    check(err < tol, (name, err, tol))
    errors[name] = max(errors.get(name, 0.), err)


def jacobian(t, r):
    return (1 - r*r) / (1 - r*t)**2


class Continuum:
    """Legendre moments and a separate chord integral with the singularity removed."""

    def __init__(self, order=192, cutoff=112):
        t, w = leggauss(order)
        self.t, self.w = t, w / 2
        self.leg = legvander(t, cutoff)[:, 1:].T * self.w
        u = (1 + t) / 2
        c = 1 - 2*u*u
        self.tc = np.outer(t, c)
        self.transverse_sq = np.outer(1 - t*t, 1 - c*c)

    def evaluate(self, r, chord=False):
        t, w = self.t, self.w
        p = w @ ((r - t) / (1 - r*t)) if r else 0.
        dp = w @ ((1 - t*t) / (1 - r*t)**2)
        f = jacobian(t, r) - 1
        df = 2*(t - r) / (1 - r*t)**3
        if chord:
            a = 1 - r*self.tc
            potential = ((1 - r*r)*a / (a*a - r*r*self.transverse_sq)**1.5 - 1) @ w
            energy = (w*f) @ potential
            slope = 2*(w*df) @ potential / dp
        else:
            moments = self.leg @ f
            energy = moments @ moments
            slope = 2*(self.leg @ df) @ moments / dp
        return p, energy, slope

    def compare_integrals(self, r):
        p, energy, slope = self.evaluate(r)
        _, direct, derivative = self.evaluate(r, chord=True)
        analytic = (r - (1 - r*r)*atanh(r)) / (r*r) if r else 0.
        dens = jacobian(self.t, r)
        compare("mass", self.w @ dens, 1.)
        compare("p_formula", p, analytic)
        compare("dipole", (self.w*self.t) @ dens, p)
        compare("C_integral", energy, direct)
        compare("slope_integral", slope, derivative)
        return dict(r=r, lam=(1-r)/(1+r), p=p, C=energy, C_chord=direct,
                    dC_dp=slope, dC_dp_chord=derivative)

    def fields(self):
        grid = np.array([self.evaluate(r) for r in np.linspace(0, R_MAX, 193)])
        check(np.all(np.diff(grid, axis=0) > 0), "grid monotonicity")
        check(grid[-1, 2] > max(FIELDS), "field bracket")
        for h in FIELDS:
            lo, hi = 0., R_MAX if h else 0.
            for _ in range(52):
                r = (lo + hi) / 2
                if self.evaluate(r)[2] < h:
                    lo = r
                else:
                    hi = r
            row = self.compare_integrals((lo + hi) / 2)
            compare("stationary", row["dC_dp_chord"], h)
            minimum = row["C"] - h*row["p"]
            check(minimum <= np.min(grid[:, 1] - h*grid[:, 0]) + ATOL, (h, "grid"))
            yield dict(h=h, r=row["r"], lam=row["lam"], p=row["p"], C=row["C"],
                       C_minus_hp=minimum, slope_chord=row["dC_dp_chord"])


def sectors(m, q):
    """Adjoint orbital Casimir on the band (i, i+q)."""
    i = np.arange(m + 1 - q)
    j = i + q
    diag = m*(m + 2)/2 - 2*(m/2 - i)*(m/2 - j)
    links = np.sqrt((m - i)*(i + 1.)*(m - j)*(j + 1.))[:-1]
    eig, basis = np.linalg.eigh(np.diag(diag) - np.diag(links, 1) - np.diag(links, -1))
    ell = np.arange(q, m + 1)
    compare("Casimir/m^2", eig / m**2, ell*(ell + 1) / m**2)
    return basis


def spin_waves(m, C):
    """Ratios of the positive single-wave weights, normalized separately for each ell."""
    k = np.arange(1, m + 1)
    cost = np.r_[0., 1 - np.cumprod(1 - 0.5/k)]
    energy = np.zeros(m + 1)
    for ell in range(1, m + 1):
        a = k[:ell]
        ratio = (ell + 1 - a)*(ell + a) / (a*(m + 1 - a))
        log_w = np.r_[0., np.cumsum(np.log(ratio))]
        w = np.exp(log_w - log_w.max())
        w /= w.sum()
        L = ell*(ell+1)
        compare("wave_mean/m", a @ w[1:] / m, L/(m*(m+2)))
        compare("wave_pair/m^2", (a*(a-1)) @ w[1:] / m**2,
                L*(L-2)/(m**2*(m+2)*(m+3)))
        energy[ell] = C * (cost[:ell+1] @ w)
    return energy


def density_rule(m):
    """Gauss rule exact for rho_m P_ell, and squared coherent-state amplitudes."""
    t, w = leggauss(m + 1)
    k = np.arange(m + 1)
    log_binom = np.r_[0., np.cumsum(np.log(k[:0:-1] / k[1:]))]
    weights = np.exp(log_binom + np.outer(np.log((1 - t)/2), k)
                     + np.outer(np.log((1 + t)/2), m - k))
    compare("binomial", weights.sum(axis=1), 1.)
    return t, legvander(t, m).T * (w/2), weights


def small_sphere(m, v, C, r, t, h, p, energy, D):
    """Evaluate the original two-body interaction by Wick contraction at both fillings."""
    M = m + 1
    i = np.arange(m)
    occ = np.zeros((2*M, m))
    occ[i+1, i], occ[M+i, i] = -np.sqrt(1-t), np.sqrt(t)
    proj = occ @ occ.T
    compare("projector", proj @ proj, proj)
    j = np.diag(np.sqrt((m-i)*(i+1)), -1)
    generators = ((j+j.T)/2, (j.T-j)/(2j), np.diag(m/2 - np.arange(M)))
    comm = [J @ proj - proj @ J for J in (np.kron(np.eye(2), g) for g in generators)]
    compare("D_matrix", sum(np.vdot(b, b).real for b in comm), D)
    for sign in (1, -1):
        matrix = proj if sign == 1 else np.eye(2*M) - proj
        P = matrix.reshape(2, M, 2, M)
        n = P[0, :, 0, :] + P[1, :, 1, :]
        compare("occupancies", n, np.eye(M) - sign*np.diag(h))
        compare("magnetization", (P[0,:,0,:].trace() - P[1,:,1,:].trace())/M, sign*p)
        hartree = np.einsum("abcd,ca,db->", v, n, n) / 2
        fock = np.einsum("abcd,sdta,tcsb->", v, P, P) / 2
        N = M - sign
        W = hartree - fock - (sqrt(2/m)*N*N - C*N)/2
        compare("scaled_W", sqrt(2*m)*(W - C/4), energy)
        for z, phi in ((0., 0.), (0.17, 0.91), (0.5, -1.3), (0.86, 2.4), (1., 0.)):
            prob = np.array([comb(m, k) * z**k * (1-z)**(m-k) for k in range(M)])
            u = np.sqrt(prob) * np.exp(1j * phi * np.arange(M))
            spin = np.einsum("i,aibj,j->ab", u.conj(), P, u)
            x = 1 - 2*z
            nz = (r-x)/(1-r*x)
            xy = -sqrt((1-r*r)*(1-x*x)) * np.exp(-1j*phi) / (1-r*x)
            local = np.array([[1+nz, xy], [xy.conjugate(), 1-nz]]) / 2
            expected = (1 - prob @ h) * local
            compare("local_spin", spin, expected if sign == 1 else np.eye(2) - expected)


def slaters(continuum):
    for m in SIZES:
        M = m + 1
        C = M * 2 * 4**m / ((2*m+1)*comb(2*m, m)) / sqrt(2*m)
        v = coulomb(m) if m <= 8 else None
        diagonal, band = sectors(m, 0), sectors(m, 1)
        waves = spin_waves(m, C)
        x, leg, prob = density_rule(m)
        i = np.arange(m)
        ell = np.arange(M)
        L = ell*(ell+1)
        for lam in SHAPES:
            r = (1-lam)/(1+lam)
            t = lam*(m-i) / (lam*(m-i) + i+1)
            h = -np.diff(np.r_[1., t, 0.])
            p = (m - 2*t.sum()) / M
            check(h.min() > 0, (m, lam, "hole weights"))
            rho = M * (prob @ h)
            moments = leg @ rho
            compare("hole_mass", moments[0], 1.)
            compare("hole_dipole", moments[1], M*p/(m+2))
            compare("multipoles", moments, M*diagonal[0]*(diagonal.T @ h)/(2*ell+1))
            direct = moments[1:] @ moments[1:]
            rho_error = max(np.max(np.abs(rho - jacobian(x, r))),
                            abs(M*h[0] - 1/lam), abs(M*h[-1] - lam))

            norms = (diagonal.T @ np.r_[0., 1-t])**2 + (diagonal.T @ np.r_[t, 0.])**2
            norms[1:] += 2 * (band.T @ np.sqrt(t*(1-t)))**2
            compare("sector_sum/m", norms.sum()/m, 1.)
            D = M - h @ h
            compare("D_sectors/m", L @ norms / m, D/m)
            leak = lam * ((1-t) @ np.r_[1-t[1:], 1.])
            compare("D_ladder", m + 2*(leak - t @ t), D)
            connected = waves @ norms / 2
            upper = C*D/(4*(m+2))
            second = (L*(L-2)) @ norms
            lower = upper - 3*C*second/(32*(m+2)*(m+3))
            check(max(0., lower) - ATOL <= connected <= upper + ATOL, (m, lam, "exchange"))
            residual = sqrt(2*m)*(connected - C/4)
            energy = direct + residual
            if lam == 1:
                compare("radial", energy, -sqrt(2*m)*C/(4*M))
            if v is not None:
                small_sphere(m, v, C, r, t, h, p, energy, D)
            p_inf, C_inf, _ = continuum.evaluate(r)
            yield dict(m=m, lam=lam, r=r, p_m=p, p_limit=p_inf, rho_north=M*h[0],
                       rho_south=M*h[-1], rho_sample_error=rho_error, D=D,
                       C_m=C, half_H1=connected, lower_H1=lower, upper_H1=upper,
                       direct=direct, exchange_shift=residual,
                       scaled_energy=energy, C_limit=C_inf)


def run(write):
    continuum = Continuum()
    angles = (0., 0.05, 0.1, 0.2, 1/3, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95, R_MAX)
    tables = {"continuum": [continuum.compare_integrals(r) for r in angles],
              "magnetization": list(continuum.fields()), "slater": list(slaters(continuum))}
    for name, rows in tables.items():
        archive(f"conformal/{name}.csv", rows, write)
    for name, error in errors.items():
        print(f"{name:20s} {error:.3g}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="regenerate the three CSV files")
    run(parser.parse_args().write)
