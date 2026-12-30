"""Exact diagonalization and two Fock-space identities on decorated rings."""

import argparse
import csv
import os
from functools import cache
from itertools import combinations, product
from math import comb, sqrt
from pathlib import Path

for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np
from scipy.linalg import eigvalsh


OUT = Path(__file__).resolve().parent
TOL = 2e-11
NU, T, U = 0.6, 1.0, 1.0
SEED = 20261229


def check(condition, message):
    if not condition:
        raise AssertionError(message)


def ring(M, strength):
    """Physical sites 0..M-1 are vertices, M+i is on edge (i,i+1)."""
    rng = np.random.default_rng(SEED + M)
    B = np.zeros((2 * M, M))
    W = np.diag(rng.uniform(-1, 1, 2 * M)).astype(complex)
    for i in range(M):
        B[M + i, i] = 1
        for j in (i, (i + 1) % M):
            B[j, i] = NU
            W[j, M + i] = complex(*rng.uniform(-1, 1, 2))
            W[M + i, j] = W[j, M + i].conjugate()
    W *= strength / np.max(np.abs(W).sum(axis=1))
    h0 = T * B @ B.T
    h = h0 + W
    eps, vecs = np.linalg.eigh(h)
    V = vecs[:, :M]
    P = V @ V.conj().T
    P0 = np.eye(2 * M) - B @ np.linalg.solve(B.T @ B, B.T)
    diagnostics = dict(W_row=np.abs(W).sum(axis=1).max(), ImW_max=np.abs(W.imag).max(),
                       P_change_F=np.linalg.norm(P - P0), width=eps[M-1] - eps[0],
                       band_gap=eps[M] - eps[M-1], min_p=P.diagonal().real.min())
    if strength:
        check(min(diagnostics.values()) > TOL, ("disorder", diagnostics))
    check(abs(diagnostics["W_row"] - strength) < TOL, "row bound")
    return h, V, P, diagnostics


@cache
def wedge(d, k):
    """c[a] annihilates site a in the ordered k-particle basis, for one spin."""
    states = list(combinations(range(d), k))
    lower = {s: i for i, s in enumerate(combinations(range(d), k - 1))} if k else {}
    c = np.zeros((d, len(lower), len(states)))
    occ = np.zeros((len(states), d))
    for j, s in enumerate(states):
        for r, a in enumerate(s):
            c[a, lower[s[:r] + s[r+1:]], j] = (-1) ** r
            occ[j, a] = 1
    return c, occ, states


def lift(A, k):
    c = wedge(len(A), k)[0]
    return np.einsum("ars,ab,brt->st", c, A, c, optimize=True)


def projected_densities(P, k):
    """bar c_x = sum_a P[x,a] c_a, with no normalization by p_x."""
    c = wedge(len(P), k)[0]
    bar = (P @ c.reshape(len(P), -1)).reshape(c.shape)
    return bar.conj().transpose(0, 2, 1) @ bar


def identity_errors(P, V, k, l):
    """Compare both sides in the full physical (k up, l down) block."""
    d, M = V.shape
    Iu, Id = np.eye(comb(d, k)), np.eye(comb(d, l))
    dim = len(Iu) * len(Id)
    I = np.eye(dim)

    def total(A):
        return np.kron(lift(A, k), Id) + np.kron(Iu, lift(A, l))

    rhs = (M - k - l) * I + total(np.eye(d) - P)
    lhs = np.zeros_like(rhs)
    nu, nd = projected_densities(P, k), projected_densities(P, l)
    for x, p in enumerate(P.diagonal().real):
        u = P[:, x] / sqrt(p)
        Tx = total(np.outer(u, u.conj())) - I
        lhs += p * (Tx @ Tx)
        rhs += (2 / p) * np.kron(nu[x], nd[x])
    err_T = np.abs(lhs - rhs).max()

    lhs.fill(0)
    for i, j in product(range(M), repeat=2):
        rho = total(np.outer(V[:, i], V[:, j].conj())) - (i == j) * I
        lhs += rho.conj().T @ rho
    up, down = np.kron(lift(P, k), Id), np.kron(Iu, lift(P, l))
    n, sz = up + down, (up - down) / 2
    spin2 = sz @ sz + sz
    if k < d and l:
        # S_P^+ maps (k,l) to (k+1,l-1). All up orbitals precede down ones.
        cu, cd = wedge(d, k + 1)[0], wedge(d, l)[0]
        sp = (-1) ** k * np.einsum("aiu,ab,bvj->uvij", cu, P, cd, optimize=True)
        sp = sp.reshape(-1, dim)
        spin2 += sp.conj().T @ sp
    rhs = M * n + M * I - (n @ n) / 2 - 2 * spin2
    err_C = np.abs(lhs - rhs).max()
    check(err_T < TOL and err_C < TOL, ("identities", k, l, err_T, err_C))
    return dict(n_up=k, n_down=l, dim=dim, err_T=err_T, err_C=err_C)


def hamiltonian(h, k, l):
    """dΓ(h) for each spin and the original on-site repulsion."""
    d = len(h)
    up, down = lift(h, k), lift(h, l)
    du, dd = len(up), len(down)
    H = np.zeros((du * dd, du * dd), dtype=complex, order="F")
    for i in range(du):
        sl = slice(i * dd, (i + 1) * dd)
        H[sl, sl] = down
    for j in range(dd):
        H[j::dd, j::dd] += up
    overlap = wedge(d, k)[1] @ wedge(d, l)[1].T
    H[np.diag_indices(len(H))] += U * overlap.ravel()
    return H


def subtract_levels(current, previous):
    """Remove one copy of the S_z+1 spectrum, including multiplicities."""
    out, j = [], 0
    for x in current:
        if j < len(previous) and abs(x - previous[j]) < TOL:
            j += 1
        else:
            out.append(x)
    check(j == len(previous), "inconsistent SU(2) spectra")
    return np.array(out)


def neutral(h, V, EF):
    """Generate the Slater determinant and all descendants, and resolve total S."""
    d, M = V.shape
    psi = np.linalg.det(V[np.array(wedge(d, M)[2])]).reshape(-1, 1)
    spectra, rows = {}, []
    residual, ground_states = 0.0, 0
    for k in range(M, -1, -1):
        l = M - k
        H = hamiltonian(h, k, l)
        err = np.linalg.norm(H @ psi.ravel() - EF * psi.ravel())
        residual = max(residual, err, abs(np.linalg.norm(psi) - 1))
        check(residual < TOL, ("descendant", k, residual))
        levels = eigvalsh(H, overwrite_a=True)
        count = int(np.count_nonzero(abs(levels - EF) < TOL))
        check(abs(levels[0] - EF) < TOL and count == 1, ("ground", k, count))
        ground_states += count
        if k < l:
            check(np.max(np.abs(levels - spectra[l-k])) < TOL, ("spin reversal", k))
        else:
            s = k - l
            spectra[s] = levels
            energies = subtract_levels(levels, spectra.get(s + 2, []))
            copies = np.count_nonzero(energies < energies[0] + TOL)
            rows.append(dict(twice_S=s, multiplets=len(energies), lowest_copies=copies,
                             E_min=energies[0], E_min_minus_EF=energies[0] - EF))
        if k:
            # S^- / sqrt((S+Sz)(S-Sz+1)) in the full site basis.
            cu, cd = wedge(d, k)[0], wedge(d, l + 1)[0]
            psi = ((-1) ** (k - 1) / sqrt(k * (l + 1))) * (cu @ psi @ cd).sum(0)
    check(sum((r["twice_S"] + 1) * r["multiplets"] for r in rows) == comb(2*d, M),
          "dimension of all total-spin sectors")
    E0, E1 = spectra[M % 2][:2]
    return rows, E0, E1 - E0, ground_states, residual


def run():
    identities, spins, numbers, gaps = [], [], [], []
    for M, strength in ((3, 0), (3, 0.01), (4, 0.01)):
        tag = dict(M=M, sample="complex" if strength else "clean")
        h, V, P, diagnostics = ring(M, strength)
        if M == 3:
            blocks = [tag | identity_errors(P, V, k, l)
                      for k, l in product(range(2*M + 1), repeat=2)]
            check(sum(b["dim"] for b in blocks) == 2 ** (4*M), "Fock dimension")
            identities.extend(blocks)
        EF = np.trace(P @ h)
        check(abs(EF.imag) < TOL, "imaginary energy")
        EF = EF.real
        rows, E0, gap, ground_states, residual = neutral(h, V, EF)
        spins.extend(tag | row for row in rows)
        energy = {M: E0}
        # The smallest |S_z| sector contains at least one state from every spin.
        for N in (range(4*M + 1) if M == 3 else range(M - 1, M + 2)):
            k, l = (N + 1) // 2, N // 2
            if N != M:
                energy[N] = eigvalsh(hamiltonian(h, k, l), subset_by_index=[0, 0],
                                     overwrite_a=True)[0]
            numbers.append(tag | dict(N=N, twice_Sz=k-l, dim=comb(2*M, k)*comb(2*M, l),
                                      E0=energy[N]))
        lower, upper = E0 - energy[M-1], energy[M+1] - E0
        check(upper - lower > TOL, ("charge gap", tag))
        if M == 3:
            lo = max((E0 - energy[n]) / (M-n) for n in range(M))
            hi = min((energy[n] - E0) / (n-M) for n in range(M+1, 4*M+1))
            check(abs(lo - lower) < TOL and abs(hi - upper) < TOL, ("other N", lo, hi))
        gaps.append(tag | diagnostics | dict(EF=EF, E0_minus_EF=E0-EF, ground_states=ground_states,
                                             multiplet_err=residual, neutral_gap=gap,
                                             mu_minus=lower, mu_plus=upper, charge_gap=upper-lower))
    return {"identities.csv": identities, "spins.csv": spins, "numbers.csv": numbers,
            "gaps.csv": gaps}


def verify(name, rows, write):
    path = OUT / name
    if write:
        with path.open("w", newline="", encoding="utf-8") as f:
            writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
            writer.writeheader()
            for row in rows:
                writer.writerow({k: format(v, ".15g") if isinstance(v, float) else v
                                 for k, v in row.items()})
    with path.open(encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f)
        check(reader.fieldnames == list(rows[0]), (name, "header"))
        for line, (saved, row) in enumerate(zip(reader, rows, strict=True), 2):
            check(None not in saved, (name, line, "extra column"))
            for key, x in row.items():
                good = abs(float(saved[key]) - x) < TOL if isinstance(x, float) else saved[key] == str(x)
                check(good, (name, line, key, saved[key], x))
    print(f"Verified {name} ({len(rows)} rows)")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="regenerate the tables before verifying")
    args = parser.parse_args()
    for name, rows in run().items():
        verify(name, rows, args.write)
