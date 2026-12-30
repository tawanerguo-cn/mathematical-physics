"""Small-system checks for the three-band Lieb lattice. Requires only NumPy."""

from itertools import combinations
from pathlib import Path
import argparse
import csv
import math

import numpy as np


HERE = Path(__file__).resolve().parent
TWOPI = 2 * np.pi


def grid(L):
    return np.indices((L, L)).reshape(2, -1).T


def flat(k, r):
    f = 1 + r * np.exp(1j * k)
    norm = np.linalg.norm(f, axis=1)
    return np.column_stack((f[:, 1], -f[:, 0])) / norm[:, None]


def momentum_block(L, r, A, q):
    k = grid(L) * (TWOPI / L)
    up, down = flat(k + A, r), flat(k + q - A, r)
    rho = (np.abs(up) ** 2).mean(axis=0)
    diag = 0.5 * (np.abs(up) ** 2 + np.abs(down) ** 2) @ rho
    Z = (down * up.conj()).T / L
    return np.diag(diag) - Z.conj().T @ Z


def bands_from_bonds(L, r, A):
    """Build the physical 3M-site hopping matrix, including the negative sea."""
    M = L * L
    h = np.zeros((3 * M, 3 * M), dtype=complex)
    for z, loc in enumerate(grid(L)):
        for j in range(2):
            to = (loc + np.eye(2, dtype=int)[j]) % L
            w = L * to[0] + to[1]
            h[3 * z, 3 * z + 1 + j] += 1
            h[3 * z, 3 * w + 1 + j] += r * np.exp(1j * A[j])
    eig, vec = np.linalg.eigh(h + h.conj().T)
    assert np.max(np.abs(eig[M:2 * M])) < 1e-12
    sea = (np.abs(vec[:, :M]) ** 2).sum(axis=1)
    return sea, vec[:, M:2 * M]


def projection_check(L, r, A):
    """Check all momentum blocks for a common A using independent real-space bands."""
    M = L * L
    sea_u, U = bands_from_bonds(L, r, A)
    sea_d, V = bands_from_bonds(L, r, -A)
    u0 = sea_u + (np.abs(U) ** 2).sum(axis=1) - 0.5
    d0 = sea_d - 0.5
    hole_part = U.T @ ((-d0)[:, None] * U.conj())
    particle_part = V.conj().T @ (u0[:, None] * V)
    contact = (U.conj()[:, :, None] * V[:, None, :]).reshape(3 * M, M * M)
    full = np.kron(hole_part, np.eye(M)) + np.kron(np.eye(M), particle_part)
    full -= contact.conj().T @ contact
    sites = grid(L)
    k = TWOPI * sites / L
    rho = (np.abs(flat(k + A, r)) ** 2).mean(axis=0)
    vacuum_error = abs(u0 @ d0 + M * (rho @ rho) / 4)

    def bloch_modes(momentum, shift):
        phases = np.exp(1j * sites @ momentum.T) / L
        edge = flat(momentum + shift, r)
        vec = np.zeros((M, 3, M), dtype=complex)
        vec[:, 1:, :] = phases[:, None, :] * edge.T[None, :, :]
        return vec.reshape(3 * M, M)

    holes = (U.conj().T @ bloch_modes(k, A)).conj()
    max_err = 0.0
    basis = []
    for q in k:
        particles = V.conj().T @ bloch_modes(k + q, -A)
        W = (holes[:, None, :] * particles[None, :, :]).reshape(M * M, M)
        basis.append(W)
        residual = full @ W - W @ momentum_block(L, r, A, q)
        max_err = max(max_err, np.max(np.abs(residual)))
    basis = np.column_stack(basis)
    orth_err = np.max(np.abs(basis.conj().T @ basis - np.eye(M * M)))
    return vacuum_error, max_err, orth_err


def lifted_density(vectors, n):
    """Second quantize each onsite rank-one density on the n-electron exterior power."""
    M = vectors.shape[1]
    states = list(combinations(range(M), n))
    indices = {state: j for j, state in enumerate(states)}
    result = np.zeros((vectors.shape[0], len(states), len(states)), complex)
    for j, state in enumerate(states):
        for t, p in enumerate(state):
            remainder = state[:t] + state[t + 1:]
            for k in range(M):
                if k in remainder:
                    continue
                target = tuple(sorted((*remainder, k)))
                sign = (-1) ** (t + target.index(k))
                result[:, indices[target], j] += sign * vectors[:, k].conj() * vectors[:, p]
    return result


def interacting_coefficient(L, r, n, theta):
    """Bottom of the original first-order compression including the sea in both spins."""
    up, dn = bands_from_bonds(L, r, theta / L), bands_from_bonds(L, r, -theta / L)
    densities = []
    for (sea, vectors), number in ((up, L * L - n), (dn, n)):
        density = lifted_density(vectors, number)
        density += (sea - 0.5)[:, None, None] * np.eye(density.shape[1])
        densities.append(density)
    interaction = sum(np.kron(a, b) for a, b in zip(*densities))
    return np.linalg.eigvalsh(interaction)[0]


def hessian(energy, step=0.0015):
    center = energy(np.zeros(2))

    def second(v):
        x = step * np.asarray(v)
        return (16 * (energy(x) + energy(-x)) - energy(2 * x) - energy(-2 * x)
                - 30 * center) / (12 * step ** 2)

    off_diag = (second([1, 1]) - second([1, -1])) / 4
    return np.array([[second([1, 0]), off_diag], [off_diag, second([0, 1])]])


def geometry(L, r):
    """Two-dimensional grid average of the amplitude term and weighted phase covariance."""
    k = np.arange(L) * (TWOPI / L)
    X = (1 + r ** 2 + 2 * r * np.cos(k))[:, None]
    S = X + X.T
    w = X * X.T / S ** 2
    b = (r * (r + np.cos(k)))[:, None] / X
    amp = r ** 2 * np.mean(np.sin(k[:, None]) ** 2 * X.T / (X * S ** 2))
    mean = np.mean(w * b) / np.mean(w)
    diag = amp + np.mean(w * (b - mean) ** 2)
    off = -np.mean(w * (b - mean) * (b.T - mean))
    return np.array([[diag, off], [off, diag]])


def elliptic(r, N=4096):
    """Direct midpoint integration of the two complete elliptic integrals, modulus k."""
    k = 2 * r / (1 + r ** 2)
    t = (np.arange(N) + 0.5) * np.pi / (2 * N)
    rad = np.sqrt(1 - k ** 2 * np.sin(t) ** 2)
    K, E = np.mean(1 / rad) * np.pi / 2, np.mean(rad) * np.pi / 2
    plus = (K - E) / (4 * np.pi)
    minus = K * (1 - (1 - k ** 2) * K / E) / (4 * np.pi)
    return np.array([[plus + minus, plus - minus], [plus - minus, plus + minus]]) / 2


def check_table(name, header, rows, write=False):
    path = HERE / name
    if write:
        with path.open("w", encoding="utf-8", newline="") as out:
            writer = csv.writer(out, delimiter="\t", lineterminator="\n")
            writer.writerow(header.split())
            for row in rows:
                writer.writerow([format(x, ".15g") for x in row])
    with path.open("r", encoding="utf-8", newline="") as inp:
        table = csv.reader(inp, delimiter="\t")
        if next(table) != header.split():
            raise ValueError(f"Unexpected column names in {path}")
        reference = np.asarray(list(table), dtype=float)
    np.testing.assert_allclose(
        reference, rows, atol=2e-8 if name == "curvatures.tsv" else 2e-12,
        rtol=1e-12, equal_nan=False, err_msg=name,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="Refresh and check the archived tables")
    args = parser.parse_args()
    matrix_rows, curvature_rows, integral_rows = [], [], []
    for L, r in [(2, 0.2), (2, 0.5), (2, 0.8), (3, 0.5), (4, 0.8)]:
        for A in [np.zeros(2), np.array([0.21, -0.07])]:
            errors = projection_check(L, r, A)
            assert max(errors) < 1e-12, (L, r, A, errors)
            matrix_rows.append((L, r, *A, *errors))
        M = L ** 2
        for n in (range(1, M) if L == 2 else [1]):
            expect = 4 * n * (M - n) / (M * (M - 1)) * geometry(L, r)
            if L == 2:
                actual = hessian(lambda theta: interacting_coefficient(L, r, n, theta))
            else:
                actual = hessian(lambda theta: np.linalg.eigvalsh(
                    momentum_block(L, r, theta / L, np.zeros(2)))[0])
            err = np.max(np.abs(actual - expect))
            assert err < 2e-7, (L, r, n, actual, expect)
            curvature_rows.append((L, r, n, *actual[0], *expect[0], err))
    for r in [0.2, 0.5, 0.8, 0.95]:
        D = elliptic(r)
        assert np.linalg.eigvalsh(D)[0] >= r ** 2 / (4 * (1 + r ** 2) ** 2)
        for L in [2, 4, 8, 16, 32, 64, 128, 256, 512]:
            DL = geometry(L, r)
            error = np.max(np.abs(DL - D))
            assert DL[0, 1] < 0 and np.linalg.eigvalsh(DL)[0] > 0
            integral_rows.append((r, L, *DL[0], *D[0], *np.linalg.eigvalsh(D), error))
        assert error < 1e-11, (r, error)
    check_table("blocks.tsv", "L r A1 A2 vacuum_error block_error orthogonality_error", matrix_rows, args.write)
    check_table("curvatures.tsv", "L r n H11 H12 expected11 expected12 max_error", curvature_rows, args.write)
    check_table("integrals.tsv", "r L DL11 DL12 D11 D12 lambda_plus lambda_minus max_error", integral_rows, args.write)
    for rows, label in [(matrix_rows, "matrix"), (curvature_rows, "curvature"), (integral_rows, "grid")]:
        maxima = [max(row[4:]) if label == "matrix" else row[-1] for row in rows
                  if label != "grid" or row[1] == 512]
        assert all(math.isfinite(x) for x in maxima)
        print(f"{label}: {len(rows)} rows, max checked error = {max(maxima):.3e}")


if __name__ == "__main__":
    main()
