"""Check (2.12) and (2.16) on a 2 x 2 torus with two sites per cell.

Run with Python 3.10+, NumPy and SciPy: python -B complex_projection.py
The clean Bloch Hamiltonian has unit gap and a lower band with |Chern| = 1.
The shifted mesh samples that model; four momenta cannot certify its topology.
Both bands are retained in the (2 up, 2 down) and (2 up, 1 down) blocks.
This tests finite matrix identities only, without estimating a stability
threshold, a many-body gap or its scaling with volume.
"""

from functools import cache
from itertools import combinations, product

import numpy as np
from scipy import sparse as sp


M, SITES = 4, 8
TOL = 2e-11  # absolute Frobenius norm of each full matrix difference


def projection(eps):
    cells = np.array(list(product(range(2), repeat=2)))
    h0 = np.zeros((SITES, SITES), complex)
    for k in np.pi * cells:
        # d/|d| has a single, regular north-pole preimage on the Bloch torus.
        x, y = k + [0.43, 0.91]
        a, b, c = np.sin(x), np.sin(y), np.cos(x) + np.cos(y) - 1
        ds = np.array([[c, a - 1j*b], [a + 1j*b, -c]])
        upper = (np.eye(2) + ds / np.linalg.norm([a, b, c])) / 2
        wave = np.exp(1j * cells @ k) / np.sqrt(M)
        h0 += np.kron(np.outer(wave, wave.conj()), upper)

    # On this two-cell-per-axis torus the coordinate differences are 0 or 1.
    sites = np.repeat(cells, 2, axis=0)
    weight = np.exp(0.7 * np.abs(sites[:, None] - sites[None, :]).sum(axis=2))
    rng = np.random.default_rng(20261230)
    w = rng.normal(size=h0.shape) + 1j * rng.normal(size=h0.shape)
    w = (w + w.conj().T) / weight
    w *= eps / np.max((weight * np.abs(w)).sum(axis=1))
    energies, vecs = np.linalg.eigh(h0 + w)
    v = vecs[:, :M]
    p = v @ v.conj().T
    if not (energies[M] - energies[M-1] > 0.9 and np.max(np.abs(p.imag)) > 0.1
            and np.linalg.norm(h0 @ p) > 1e-8 and p.diagonal().real.min() > 0):
        raise AssertionError("Expected a complex, band-mixing, gapped sample")
    return p, v


def states(up, down):
    return [u + d for u in combinations(range(SITES), up)
            for d in combinations(range(SITES, 2*SITES), down)]


@cache
def annihilators(up, down, spin):
    """Stack c_{a,spin} vertically, with all up modes before all down modes."""
    source = states(up, down)
    target = states(up - (spin == 0), down - (spin == 1))
    index = {s: i for i, s in enumerate(target)}
    rows, cols, signs = [], [], []
    for j, s in enumerate(source):
        for r, mode in enumerate(s):
            if mode // SITES == spin:
                rows.append((mode % SITES) * len(target) + index[s[:r] + s[r+1:]])
                cols.append(j)
                signs.append((-1)**r)
    return sp.csr_matrix((signs, (rows, cols)), shape=(SITES*len(target), len(source)))


def act(a, operators):
    """Multiply the site index of a stack of annihilation operators by a."""
    return sp.kron(a, sp.eye(operators.shape[0] // SITES), format="csr") @ operators


def check_block(p, v, up, down):
    cu, cd = (annihilators(up, down, spin) for spin in (0, 1))
    identity = sp.eye(cu.shape[1], format="csr")

    def lift(a):
        return cu.getH() @ act(a, cu) + cd.getH() @ act(a, cd)

    # (2.12): normalized occupations on the left, unnormalized pair
    # annihilation c_down(P|x>) c_up(P|x>) on the right.
    lhs = sp.csr_matrix(identity.shape, dtype=complex)
    rhs = (M - up - down) * identity + lift(np.eye(SITES) - p)
    for x, px in enumerate(p.diagonal().real):
        u = p[:, x] / np.sqrt(px)
        t = lift(np.outer(u, u.conj())) - identity
        lhs += px * (t @ t)
        row = p[x:x+1, :]
        pair = act(row, annihilators(up-1, down, 1)) @ act(row, cu)
        rhs += (2 / px) * (pair.getH() @ pair)
    err_t = sp.linalg.norm(lhs - rhs)

    # (2.16): band matrix units versus physical-site spin transfers to
    # the two neighboring spin blocks, including their fermionic signs.
    lhs = sp.csr_matrix(identity.shape, dtype=complex)
    for i, j in product(range(M), repeat=2):
        rho = lift(np.outer(v[:, i], v[:, j].conj())) - (i == j) * identity
        lhs += rho.getH() @ rho
    nu, nd = cu.getH() @ act(p, cu), cd.getH() @ act(p, cd)
    n, sz = nu + nd, (nu - nd) / 2
    plus = annihilators(up+1, down-1, 0).getH() @ act(p, cd)
    minus = annihilators(up-1, down+1, 1).getH() @ act(p, cu)
    spin2 = sz @ sz + (plus.getH() @ plus + minus.getH() @ minus) / 2
    rhs = M * (n + identity) - (n @ n) / 2 - 2 * spin2
    err_c = sp.linalg.norm(lhs - rhs)
    print(f"  ({up},{down}) dim={identity.shape[0]}  (2.12)={err_t:.3e}  (2.16)={err_c:.3e}")
    if not (err_t < TOL and err_c < TOL):
        raise AssertionError(f"Frobenius error exceeds tolerance {TOL}")


if __name__ == "__main__":
    for eps in (1e-5, 1e-2):
        p, v = projection(eps)
        print(f"Weighted row sum={eps:g}, max |Im P|={np.max(np.abs(p.imag)):.6f}")
        check_block(p, v, 2, 2)
        check_block(p, v, 2, 1)  # also exercises the nonzero M - N term
