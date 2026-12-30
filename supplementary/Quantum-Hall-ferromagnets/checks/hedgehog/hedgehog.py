"""Charged Coulomb ground multiplets and radial determinants on small spheres."""

import argparse
import sys
from collections import Counter
from itertools import combinations, permutations
from math import comb, factorial, sqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.dont_write_bytecode = True
sys.path.insert(0, str(HERE.parent))
# check.py also limits BLAS to one thread before importing NumPy.
from check import ATOL, CLUSTER, archive, check, coulomb, pair_sign, scattering
import numpy as np
from numpy.polynomial.legendre import leggauss, legvander

PAULI = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
IDENTITY = np.eye(2)
ERRORS = Counter()


def close(name, a, b):
    error = float(np.max(np.abs(a - b)))
    check(error < ATOL, (name, error, a, b))
    ERRORS[name] = max(ERRORS[name], error)


def generators(m):
    """Index a increases with L_z, as in ../check.py. Spin is the outer index."""
    plus = np.diag([sqrt((m - a) * (a + 1)) for a in range(m)], -1)
    return np.array([(plus + plus.T) / 2, (plus - plus.T) / (2j),
                     np.diag(np.arange(m + 1) - m / 2)])


class Sector:
    def __init__(self, m, d):
        self.m, self.M, self.N = m, m + 1, m + 1 + d
        slots = range(2 * self.M)
        self.occ = np.array(list(combinations(slots, self.N)))
        # In row I of the N-particle basis, remove its kth electron.
        # rest[I,k] labels the resulting (N-1)-particle basis vector.
        sub = {sum(1 << i for i in occ): k
               for k, occ in enumerate(combinations(slots, self.N - 1))}
        self.width = len(sub)
        self.masks = (1 << self.occ).sum(axis=1)
        self.rest = np.array([[sub[mask ^ (1 << i)] for i in occ]
                              for mask, occ in zip(self.masks, self.occ)])
        self.signs = (-1.) ** np.arange(self.N)

    def act(self, A, psi):
        """dGamma(A) psi via the columns c_i psi, then the adjoint contraction."""
        removed = np.zeros((len(A), self.width), dtype=psi.dtype)
        removed[self.occ, self.rest] = psi[:, None] * self.signs
        return (A @ removed)[self.occ, self.rest] @ self.signs

    def ground(self, terms, L):
        # The least nonnegative weight occurs once in every (S,L) irrep.
        M, m = self.M, self.m
        sz = np.where(self.occ < M, 1, -1).sum(axis=1)
        lz = (2 * (self.occ % M) - m).sum(axis=1)
        block = np.flatnonzero((sz == m % 2) & (lz == m % 2))
        index = {int(self.masks[i]): k for k, i in enumerate(block)}
        H = np.zeros((len(block), len(block)))
        for k, i in enumerate(block):
            for r, s in combinations(self.occ[i].tolist(), 2):
                rest = int(self.masks[i]) ^ (1 << r) ^ (1 << s)
                for p, q, value in terms[r, s]:
                    pair = (1 << p) | (1 << q)
                    if not rest & pair:
                        H[index[rest | pair], k] += (value * pair_sign(rest, r, s)
                                                      * pair_sign(rest, p, q))
        close("Hermitian", H, H.T)
        e, vectors = np.linalg.eigh(H)
        check(len(e) == 1 or e[1] - e[0] > CLUSTER, (m, self.N, "ground copies"))
        psi = np.zeros(len(sz))
        psi[block] = vectors[:, 0]
        # Test highest weights before using them to form the simultaneous singlet.
        S_plus = np.kron([[0, 1], [0, 0]], np.eye(M))
        L_plus = np.kron(IDENTITY, L[0] + 1j * L[1])
        for op in (S_plus, L_plus):
            close("highest weight", np.linalg.norm(self.act(op, psi)), 0.)
        if m % 2:
            psi = self.act((S_plus - L_plus).conj().T / sqrt(2), psi)
        return float(e[0]), psi, len(block)

    def radial(self, L, d):
        # Exterior product of occupied eigenvectors of sigma.L.
        coupling = sum(np.kron(s, l) for s, l in zip(PAULI, L))
        e, U = np.linalg.eigh(coupling)
        occupied = U[:, d * e > 0]
        check(occupied.shape[1] == self.N, "Slater rank")
        return np.linalg.det(occupied[self.occ])


def first_moment(sector, psi, L):
    scale = 6 / (sector.M * (sector.m + 2))
    B = {(a, i): scale * np.kron(s, l)
         for a, s in enumerate(PAULI) for i, l in enumerate(L)}
    applied = {k: sector.act(op, psi) for k, op in B.items()}
    dipole = sum(np.vdot(v, v).real for v in applied.values()) / 3
    det = 0j
    for cols in permutations(range(3)):
        sign = (-1) ** sum(a > b for a, b in combinations(cols, 2))
        for rows in permutations(range(3)):
            a, b, c = ((r, cols[r]) for r in rows)
            det += sign * np.vdot(applied[a], sector.act(B[b], applied[c])) / 6
    close("real Weyl", det.imag, 0.)
    return float(dipole), float(det.real)


def coherent(m, y):
    # sin^2(theta/2) = y, azimuth zero. North is the last orbital.
    return np.array([sqrt(comb(m, a) * (1 - y)**a * y**(m - a))
                     for a in range(m + 1)])


def operator_fierz(sector):
    """Check a noncommuting pair before taking any state or rotational average."""
    eye = np.eye(len(sector.occ))
    u = coherent(sector.m, 1 / 3)
    w = coherent(sector.m, 3 / 5) * np.exp(.71j * np.arange(sector.M))

    def lift(A, spin):
        op = np.kron(spin, A)
        return np.column_stack([sector.act(op, v) for v in eye])

    def anti(A, B):
        return A @ B + B @ A

    X, Z, E = np.outer(u, u.conj()), np.outer(w, w.conj()), np.outer(u, w.conj())
    Dx, Dz = lift(X, IDENTITY) - eye, lift(Z, IDENTITY) - eye
    check(np.linalg.norm(Dx @ Dz - Dz @ Dx) > .01, "commuting test pair")
    T = lift(E, IDENTITY) - np.trace(E) * eye
    spin = sum(anti(lift(X, s), lift(Z, s)) for s in PAULI)
    close("operator Fierz", T.conj().T @ T, (eye + Dz - Dx) / 2
          - (anti(Dx, Dz) + spin) / 4 + abs(np.trace(E))**2 * eye)


def angular_weights(m, L, ys):
    """Squared projection of E_xz onto the adjoint angular momentum ell."""
    I = np.eye(m + 1)
    ad = [np.kron(l, I) - np.kron(I, l.T) for l in L]
    e, U = np.linalg.eigh(sum(a @ a for a in ad))
    ell = np.arange(m + 1)
    labels = np.repeat(ell, 2 * ell + 1)
    close("adjoint Casimir", e, labels * (labels + 1))
    weights = []
    for y in ys:
        E = np.outer(coherent(m, 0.), coherent(m, y))
        p = np.bincount(labels, weights=abs(U.conj().T @ E.ravel())**2)
        exact = []
        for l in range(m + 1):
            p0 = (2 * l + 1) * factorial(m)**2 / (factorial(m - l) * factorial(m + l + 1))
            exact.append(p0 * sum(comb(l, k) * comb(l + k, k) * y**k * (1 - y)**(m - k)
                                  for k in range(l + 1)))
        close("p_ell", p, np.array(exact))
        weights.append(p)
    return np.array(weights)


def two_point(sector, psi, ys):
    def apply(P, spin):
        return sector.act(np.kron(spin, P), psi)

    def T(A):
        return apply(A, IDENTITY) - np.trace(A) * psi

    u = coherent(sector.m, 0.)
    X = np.outer(u, u)
    Dx = T(X)
    sx = [apply(X, s) for s in PAULI]
    results = []
    for y in ys:
        w = coherent(sector.m, y)
        Z = np.outer(w, w)
        D = np.vdot(Dx, T(Z))
        C = sum(np.vdot(v, apply(Z, s)) for s, v in zip(PAULI, sx))
        v = T(np.outer(u, w))
        F = np.vdot(v, v).real
        close("real pair", np.array([D.imag, C.imag]), 0.)
        close("Fierz", F, (1 - D - C) / 2 + (1 - y)**sector.m)
        results.append([D.real, C.real, F])
    return np.array(results)


def measure(sector, L, d, kind, psi, energy, ys, quadrature, p):
    m, M, N = sector.m, sector.M, sector.N
    close("norm", np.vdot(psi, psi), 1.)
    spin2 = 0.
    for s, l in zip(PAULI, L):
        v = sector.act(np.kron(s / 2, np.eye(M)), psi)
        spin2 += np.vdot(v, v).real
        close("simultaneous singlet", np.linalg.norm(v + sector.act(np.kron(IDENTITY, l), psi)), 0.)
    dipole, det = first_moment(sector, psi, L)
    check(d * det > 0, (m, d, kind, "chirality", det))
    if m == 1:
        close("one electron", det, d * .75)
    pairs = two_point(sector, psi, ys)
    density_S = M * pairs[0, 0]
    D, C = (quadrature @ pairs[-M:, :2]).T
    check(min(D.min(), C.min()) > -ATOL, "negative Legendre coefficient")
    close("monopole", D[0], 1 / M**2)
    close("spin integral", C[0], 4 * spin2 / M**2)
    close("dipole", C[1], dipole)
    close("transport", pairs[:, 2], p @ (D / p[0]))
    ell = np.arange(M)
    close("Legendre reconstruction", pairs[:, :2],
          legvander(1 - 2 * ys, m) @ np.column_stack([D, C]))
    a = sqrt(2 / m)
    exchange = M * 2 * 4**m * factorial(m)**2 / (sqrt(2 * m) * factorial(2 * m + 1))
    affine = a * M * (N - M / 2) - exchange * N / 2
    calculated = affine + a * M**2 / 2 * np.sum(D / (2 * ell + 1))
    if kind == "radial":
        energy = affine + a / 2 + m * exchange / (4 * M)
        close("radial density", density_S, 1.)
        close("radial spin", spin2, m * (m + 2) / (2 * M))
        J = m * (m + 2) / 4
        scale = 6 / (M * (m + 2))
        close("radial Weyl", det, d * scale**3 * (
            (2 * J / 3)**3 + 4 * J**2 / (3 * M) + J * (8 * J - 14 / 3) / M**2))
        close("radial F", pairs[:, 2], ((1 - ys)**m + m + m**2 * ys) / M**2)
        close("radial C", pairs[:, 1],
              (m**2 * (1 - 2 * ys + (1 - ys)**(m - 1)) + m * (m + 3) * (1 - ys)**m) / M**2)
    else:
        close("ground spin", spin2, (m % 2) * .75)
    close("energy", calculated, energy)
    key = dict(m=m, d=d, state=kind)
    summary = dict(**key, energy=energy, spin2=float(spin2), density_S=float(density_S),
                   spin_l1=dipole, det_W=det)
    angles = [dict(**key, y=float(y), DD=float(a), spin_dot=float(b), F=float(f))
              for y, (a, b, f) in zip(ys[:5], pairs[:5])]
    harmonics = [dict(**key, ell=l, DD_l=float(d_l), spin_l=float(c_l))
                 for l, (d_l, c_l) in enumerate(zip(D, C))]
    return summary, angles, harmonics, np.r_[spin2, density_S, d * det, D, C, pairs.ravel()]


def run():
    summary, angles, harmonics = [], [], []
    largest = 0
    for m in range(1, 7):
        L = generators(m)
        terms = scattering(coulomb(m))
        nodes, weights = leggauss(m + 1)
        ys = np.r_[np.linspace(0., 1., 5), (1 - nodes) / 2]
        quadrature = ((2 * np.arange(m + 1) + 1)[:, None]
                      * legvander(nodes, m).T * weights / 2)
        p = angular_weights(m, L, ys)
        minus = {}
        for d in (-1, 1):
            sector = Sector(m, d)
            if m == 2:
                operator_fierz(sector)
            energy, ground, size = sector.ground(terms, L)
            largest = max(largest, size)
            for kind, psi in (("ground", ground), ("radial", sector.radial(L, d))):
                row, pairs, spectrum, values = measure(
                    sector, L, d, kind, psi, energy, ys, quadrature, p)
                check(row["energy"] >= energy - ATOL, "variational principle")
                summary.append(row)
                angles.extend(pairs)
                harmonics.extend(spectrum)
                if d == -1:
                    minus[kind] = values
                else:
                    close("particle-hole", values, minus[kind])
    print("largest many-body block:", largest)
    print("max absolute errors:", dict(ERRORS))
    return {"summary.csv": summary, "angles.csv": angles, "multipoles.csv": harmonics}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="regenerate and reread all three tables")
    args = parser.parse_args()
    for name, rows in run().items():
        archive(HERE / name, rows, args.write)
