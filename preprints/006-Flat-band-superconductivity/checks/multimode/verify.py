"""Check the two-pair quasimodes, their exchange terms and the exact eta ladder."""

import csv
import sys
from itertools import combinations, combinations_with_replacement
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from check import bloch, densities, wedge  # also sets BLAS to one thread
import numpy as np


TOL = 2e-11
norm = np.linalg.norm


def check_zero(error):
    if not 0 <= error < TOL:
        raise AssertionError(f"error {error} exceeds tolerance {TOL}")
    return error


def h_block(density, indices, k):
    """All 2M orbitals, without replacing their sum by a single-cell term."""
    s, t = indices
    h = (k / 2) * np.eye(len(s), dtype=complex)
    for n in density:
        h -= n[np.ix_(s, s)] * n[np.ix_(t, t)].conj()
    check_zero(norm(h - h.conj().T))
    return h


def check_ladder(grid, one, two, annihilator, blocks1, blocks2):
    """Check H_2 eta^+ = eta^+ H_1 in every momentum block and split off ker eta^-."""
    M = len(grid)
    d = two.shape[1]
    lift = np.einsum("ias,ibt->stab", annihilator, annihilator).reshape(d*d, M*M)
    identity = np.eye(M).ravel()
    check_zero(norm(lift.T @ lift - (M-2)*np.eye(M*M) - np.outer(identity, identity)))
    blocks = {}
    spectra = [[], [], []]
    ladder_error = 0.0
    remainder = lift.copy()
    for q, first, second in zip(grid, blocks1, blocks2):
        h1, h2 = h_block(one, first, 1), h_block(two, second, 2)
        index = np.ix_(np.ravel_multi_index(second, (d, d)), np.ravel_multi_index(first, (M, M)))
        e = lift[index]
        remainder[index] = 0
        ladder_error = max(ladder_error, check_zero(norm(h2 @ e - e @ h1)))
        kernel = np.linalg.qr(e, mode="complete")[0][:, e.shape[1]:]
        check_zero(norm(e.T @ kernel))
        primitive = kernel.T @ h2 @ kernel
        for values, matrix in zip(spectra, (h1, h2, primitive)):
            values.extend(np.linalg.eigvalsh(matrix))
        blocks[tuple(q)] = second, h2
    check_zero(norm(remainder))
    w1, w2, wprim = map(np.sort, spectra)
    split_error = check_zero(abs(w2 - np.sort(np.r_[w1, wprim])).max())
    check_zero(max(abs(w1[0]), abs(w2[0])))
    if min(w1[1], w2[1]) <= TOL:
        raise AssertionError("extra zero mode")
    summary = dict(dim1=len(w1), dim2=len(w2), dim_primitive=len(wprim),
                   gap1=w1[1], gap2=w2[1], min_primitive=wprim[0],
                   mult1=np.count_nonzero(abs(w1-w1[1]) < TOL),
                   mult2=np.count_nonzero(abs(w2-w2[1]) < TOL),
                   ladder_error=ladder_error, split_error=split_error)
    return lift, blocks, summary


def one_pair(V, grid, L, F):
    """Construct one top eigenvector per q and its commutator map (site to HS)."""
    M = len(grid)
    weights = abs((V @ V.conj().T)[:2].reshape(2, M, 2))**2
    modes, energies, maps, op = [], [], [], []
    for n in grid:
        phase = np.exp((2j*np.pi/L) * (grid @ n))
        K = np.einsum("adb,d->ab", weights, phase)
        check_zero(norm(K - K.conj().T))
        lam, vectors = np.linalg.eigh(K)
        # Model I, L=2 has scalar blocks away from q=0. Fix a reproducible choice.
        v = vectors[:, -1] if lam[1] - lam[0] > TOL else np.ones(2) / np.sqrt(2)
        v = v * np.exp(-1j*np.angle(v[0])) / np.sqrt(lam[-1])
        epsilon = 0.5 - lam[-1] if n.any() else 0.0
        C = np.einsum("x,xij->ij", np.kron(phase, v), F) / np.sqrt(M)
        Z = F @ C - C @ F
        check_zero(norm(0.5*(F @ Z - Z @ F).sum(axis=0) - epsilon*C))
        check_zero(abs(norm(Z)**2 - 2*epsilon))
        # The two rank-one terms in (10) each retain a Parseval-frame factor.
        f = V.conj().T
        local = np.repeat(phase, 2) / np.sqrt(M)
        bound = (norm(C @ f - local*f, axis=0).max()
                 + norm(C.conj().T @ f - local.conj()*f, axis=0).max())
        matrix = Z.reshape(2*M, M*M)
        op.append(norm(matrix, 2))
        check_zero(max(0.0, op[-1] - bound))
        maps.append(matrix)
        modes.append(C)
        energies.append(epsilon)
    flat = np.array(modes).reshape(M, -1)
    check_zero(norm(flat.conj() @ flat.T - np.eye(M)))
    check_zero(norm(modes[0] - np.eye(M)/np.sqrt(M)))
    return modes, energies, maps, op


def immersion(M):
    """Isometric embedding of the ordered Slater basis into the full tensor square."""
    pairs = list(combinations(range(M), 2))
    J = np.zeros((M*M, len(pairs)))
    for k, (i, j) in enumerate(pairs):
        J[i*M+j, k], J[j*M+i, k] = 1/np.sqrt(2), -1/np.sqrt(2)
    check_zero(norm(J.T @ J - np.eye(len(pairs))))
    return J


def check_gram(modes, pairs, states):
    """Compare every Gram entry to both leading terms and both exchange traces."""
    W = np.stack(states)
    gram = W.conj() @ W.T
    leading = np.diag([0.5 if a == b else 0.25 for a, b in pairs])
    products = [[A.conj().T @ B for B in modes] for A in modes]
    exchange = np.empty_like(gram)
    for i, (a, b) in enumerate(pairs):
        for j, (c, d) in enumerate(pairs):
            exchange[i, j] = 0.25 * np.trace(products[a][c] @ products[b][d]
                                              + products[a][d] @ products[b][c])
    gram_error = check_zero(abs(gram - leading + exchange).max())
    check_zero(max(0.0, abs(exchange).max() - 0.5*max(norm(A, 2)**2 for A in modes)))
    eigenvalues = np.linalg.eigvalsh(gram)
    return dict(gram_rank=np.count_nonzero(eigenvalues > TOL), gram_min=eigenvalues[0],
                exchange_max=abs(exchange).max(), gram_error=gram_error)


def verify(model, L):
    grid = np.array(list(np.ndindex(L, L)))
    M = len(grid)
    V = bloch(model, L, grid, 0)
    c1, blocks1 = wedge(L, 1, grid)
    c2, blocks2 = wedge(L, 2, grid)
    F, two = densities(V, c1, 1), densities(V, c2, 2)
    check_zero(norm(F @ F - 0.5*F))
    lift, blocks, summary = check_ladder(grid, F, two, c2, blocks1, blocks2)
    modes, energy, Z, op = one_pair(V, grid, L, F)
    J = immersion(M)
    pairs = list(combinations_with_replacement(range(M), 2))
    states, rows = [], []
    for a, b in pairs:
        A, B = modes[a], modes[b]
        W = J.T @ np.kron(A, B) @ J
        check_zero(norm(W - J.T @ np.kron(B, A) @ J))
        states.append(W.ravel())
        if a == 0:
            check_zero(norm(lift @ B.ravel() - 2*np.sqrt(M)*W.ravel()))
        contraction = (np.trace(A)*B + np.trace(B)*A - A @ B - B @ A) / 2
        check_zero(norm(lift.T @ W.ravel() - contraction.ravel()))
        index, h2 = blocks[tuple((grid[a]+grid[b]) % L)]
        outside = W.copy()
        outside[index] = 0
        check_zero(norm(outside))
        target = energy[a] + energy[b]
        residual = -target*W
        residual[index] += h2 @ W[index]
        # Z_a^T Z_b has axes (ik, jl), while the tensor product has (ij, kl).
        cross = (Z[a].T @ Z[b]).reshape((M,)*4).transpose(0, 2, 1, 3).reshape(M*M, M*M)
        error = check_zero(norm(residual - J.T @ cross @ J))
        bound = min(op[a]*np.sqrt(2*energy[b]), op[b]*np.sqrt(2*energy[a]))
        check_zero(max(0.0, norm(residual)-norm(cross), norm(cross)-bound))
        rows.append(dict(model=model, L=L, ax=grid[a, 0], ay=grid[a, 1],
                         bx=grid[b, 0], by=grid[b, 1], target=target, norm2=norm(W)**2,
                         leading=0.5 if a == b else 0.25, residual=norm(residual),
                         cross=norm(cross), bound=bound, identity_error=error))
    summary.update(check_gram(modes, pairs, states))
    summary.update(pairs=len(pairs), residual_max=max(r["residual"] for r in rows),
                   identity_error=max(r["identity_error"] for r in rows))
    return dict(model=model, L=L, **summary), rows


def write(name, rows):
    with (HERE / name).open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: f"{v:.14g}" if isinstance(v, (float, np.floating)) else v
                             for k, v in row.items()})


if __name__ == "__main__":
    results, samples = [], []
    for model in ("I", "II"):
        for L in (2, 3):
            summary, rows = verify(model, L)
            results.append(summary)
            samples.extend(rows)
    write("sectors.csv", results)
    write("modes.csv", samples)
    print(f"Checked {len(results)} sectors and {len(samples)} unordered momentum pairs.")
