"""Finite-size checks of the two-colour Motzkin chain in the neutral sector."""

import argparse
import csv
import os
from fractions import Fraction
from math import comb, log
from pathlib import Path

for variable in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[variable] = "1"

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import eigsh


D = 5  # 0, u1, u2, d1, d2
CHARGE = np.array([[0, 0], [1, 0], [0, 1], [-1, 0], [0, -1]])
SEED = 20261229


def digits(ids, n):
    return (ids[:, None] // D**np.arange(n-1, -1, -1)) % D


def neutral(n):
    """Join the two halves by their two opposite colour charges."""
    half = n//2
    left = CHARGE[digits(np.arange(D**half), half)].sum(axis=1)
    right = CHARGE[digits(np.arange(D**(n-half)), n-half)].sum(axis=1)
    parts = []
    for charge in np.unique(left, axis=0):
        a = np.flatnonzero((left == charge).all(axis=1))
        b = np.flatnonzero((right == -charge).all(axis=1))
        parts.append((a[:, None]*len(right)+b).ravel())
    ids = np.sort(np.concatenate(parts))
    assert len(ids) == sum(comb(n, 2*k)*comb(2*k, k)**2 for k in range(n//2+1))
    return ids


def local(t):
    """Integer row factors for the bond, in the order swaps, peaks, mismatches."""
    p, q = t.numerator, t.denominator
    den = p*p + q*q
    pair = np.eye(D**2, dtype=np.int64).reshape(D, D, D**2)
    swaps, peaks, cross = [], [], []
    witness = np.zeros((D**2, D**2), dtype=np.int64)
    for a in (1, 2):
        swaps.extend((q*pair[a, 0] - p*pair[0, a],
                      q*pair[0, a+2] - p*pair[a+2, 0]))
        peaks.append(q*pair[a, a+2] - p*pair[0, 0])
        cross.append(pair[3-a, a+2])
        witness += np.outer(cross[-1], pair[0, a+2] + pair[a, 0])
    f, c = np.array(swaps+peaks), np.array(cross)
    bond = f.T @ f + den*(c.T @ c)
    return bond, den, np.vstack([f/np.sqrt(den), c]), witness + witness.T


def random_h():
    rng = np.random.default_rng(SEED)
    z = rng.standard_normal((D**2, D**2)) + 1j*rng.standard_normal((D**2, D**2))
    z = np.triu(z, k=1)
    h = z + z.conj().T
    h /= np.max(np.abs(np.linalg.eigvalsh(h)))
    assert (h == h.conj().T).all() and not h.diagonal().any()
    return h


def boundary(ids, n):
    first, last = ids//D**(n-1), ids % D
    return (first > 2).astype(np.int64) + ((last > 0) & (last <= 2))


def tensor_sum(n, bond, strength):
    """Explicit sparse Kronecker sum for the smallest full-space comparisons."""
    eye = lambda k: sparse.eye(D**k, format="csr", dtype=bond.dtype)
    out = sparse.diags(strength*boundary(np.arange(D**n), n), format="csr",
                       dtype=bond.dtype)
    for j in range(n-1):
        out = out + sparse.kron(eye(j), sparse.kron(bond, eye(n-2-j), format="csr"),
                                format="csr")
    return out


def reference(ids, n, bond, den):
    """Select neutral rows and columns during tensor assembly, preserving the diagonal."""
    matrix = sparse.diags(den*boundary(ids, n), format="csr", dtype=np.int64)
    for j in range(n-1):
        stride = D**(n-2-j)
        pair = ids//stride % D**2
        rows, cols, values = [], [], []
        for src in np.flatnonzero(bond.any(axis=0)):
            columns = np.flatnonzero(pair == src)
            for dst in np.flatnonzero(bond[:, src]):
                changed = ids[columns] + (dst-src)*stride
                target = np.searchsorted(ids, changed)
                assert np.array_equal(ids[target], changed)
                rows.append(target)
                cols.append(columns)
                values.append(np.full(len(columns), bond[dst, src]))
        matrix += sparse.csr_matrix((np.concatenate(values),
                                     (np.concatenate(rows), np.concatenate(cols))),
                                    shape=matrix.shape)
    assert (matrix - matrix.T).nnz == 0
    if n <= 5:
        full = tensor_sum(n, bond, den)
        assert (matrix - full[ids][:, ids]).nnz == 0
    return matrix


def ground(words, t):
    """Unnormalised integer ground amplitudes, using a base-3 stack for the colours."""
    m, n = words.shape
    valid = np.ones(m, dtype=bool)
    stack, height, area = np.zeros((3, m), dtype=np.int64)
    for letter in words.T:
        up = (letter > 0) & (letter <= 2)
        down = letter > 2
        valid &= ~down | (stack % 3 == letter-2)
        stack[up] = 3*stack[up] + letter[up]
        stack[down] //= 3
        height += up.astype(np.int64) - down
        area += height
    valid &= (stack == 0) & (height == 0)
    g = np.zeros(m, dtype=np.int64)
    g[valid] = t.numerator**area[valid]*t.denominator**(n*n//4-area[valid])
    return g


def entropy(ids, psi, n):
    """SVD by left colour charge. Each right charge belongs to a single block."""
    left, right = np.divmod(ids, D**(n-n//2))
    charge = CHARGE[digits(left, n//2)].sum(axis=1)
    blocks = []
    for value in np.unique(charge, axis=0):
        take = (charge == value).all(axis=1)
        row, r = np.unique(left[take], return_inverse=True)
        col, c = np.unique(right[take], return_inverse=True)
        a = np.zeros((len(row), len(col)))
        a[r, c] = psi[take]
        blocks.append(np.linalg.svd(a, compute_uv=False)**2)
    prob = np.concatenate(blocks)
    assert abs(prob.sum() - 1) < 1e-11
    prob = prob[prob > 0]
    return -float(prob @ np.log(prob))


def row(ids, values, n):
    return sparse.csr_matrix((values, (np.zeros_like(ids), ids)), shape=(1, D**n))


def observables(ids, psi, n, bond, den, factors, hs):
    """Accumulate full-space images before computing the centred squared norms."""
    bulk = bond/den
    deformed = [bulk @ h @ bulk for h in hs]
    images = [row(ids, psi*boundary(ids, n), n) for _ in hs]
    energies = np.zeros(len(factors))
    for j in range(n-1):
        stride = D**(n-2-j)
        pair = ids//stride % D**2
        env, columns = np.unique(ids-pair*stride, return_inverse=True)
        slabs = np.zeros((D**2, len(env)))
        slabs[pair, columns] = psi
        energies += ((factors @ slabs)**2).sum(axis=1)
        for k, op in enumerate(deformed):
            out = op @ slabs
            ab, e = np.nonzero(out)
            images[k] += row(env[e] + ab*stride, out[ab, e], n)
    state = row(ids, psi, n)
    variances = []
    for image, op in zip(images, deformed):
        if n <= 5:
            explicit = state @ tensor_sum(n, op, 1).T
            assert np.linalg.norm((image-explicit).data) < 1e-12
        mean = (image @ state.T)[0, 0]
        assert abs(mean.imag) < 1e-12
        variances.append(float(np.linalg.norm((image-mean.real*state).data)**2))
    return energies[:4].sum(), energies.sum() + np.dot(boundary(ids, n), psi**2), variances


def check(n, t, h):
    ids = neutral(n)
    steps = digits(ids, n)
    bond, den, factors, witness = local(t)
    matrix = reference(ids, n, bond, den)
    g = ground(steps, t)
    clean = g != 0
    assert not (matrix @ g).any() and matrix[clean][:, ~clean].nnz == 0
    g = g/np.linalg.norm(g)
    ref = matrix.astype(float)/den
    shift = -float(t)**(-n*n/4-n/2)
    values, vectors = eigsh(ref, k=4, sigma=shift, which="LM", tol=0,
                            v0=np.random.default_rng(17+n).standard_normal(len(ids)))
    residuals = np.linalg.norm(ref @ vectors - vectors*values, axis=0)
    assert max(residuals) < 1e-11
    assert abs(values[0]) < 1e-12 and abs(g @ vectors[:, 0]) > 1-1e-10
    assert values[1] > 0 and values[2] - values[1] > 100*max(residuals)
    x = vectors[:, 1]
    leakage = np.linalg.norm(x[~clean])
    # Only discard roundoff in a disconnected component after testing the full eigenpair.
    if leakage < 1e-8:
        x[~clean] = 0
    x -= (x @ g)*g
    x /= np.linalg.norm(x)
    ends = ((steps[:, 0] == 1) & (steps[:, -1] == 3)).astype(int)
    ends -= (steps[:, 0] == 2) & (steps[:, -1] == 4)
    trial = ends*ground(steps[:, 1:-1], t)
    trial = trial/np.linalg.norm(trial)
    overlap = abs(x @ trial)
    support = x != 0
    swap, gap, (variance, var_star) = observables(
        ids[support], x[support], n, bond, den, factors, [h, witness])
    residual = np.linalg.norm(ref @ x - gap*x)
    assert abs(gap-values[1]) < 1e-12 and residual < min(1e-11, 1e-5*gap)
    star_err = abs(var_star-swap/(1+float(t)**2))/gap
    if leakage < 1e-8:
        assert star_err < 1e-10
    return dict(t=str(t), N=n, dim=len(ids), gap=gap, neg_log_gap=-log(gap),
                neg_log_t_gap=-log(gap)/log(float(t)), next_energy=values[2],
                gap_over_rho_prev=gap*float(t)**(n*n/4+n/2-0.25),
                entropy=entropy(ids[support], x[support], n),
                entropy_ground=entropy(ids[clean], g[clean], n),
                entropy_trial=entropy(ids[trial != 0], trial[trial != 0], n),
                overlap=overlap, variance=variance, variance_over_gap=variance/gap,
                swap_over_gap=swap/gap, var_star_over_gap=var_star/gap,
                star_err_over_gap=star_err, outside_clean_norm=leakage,
                residual=residual, residual_over_gap=residual/gap,
                largest_raw_residual=max(residuals))


def main():
    if not __debug__:
        raise RuntimeError("Run without -O to keep all numerical checks enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="Replace neutral.csv after all checks")
    args = parser.parse_args()
    h = random_h()
    results = []
    for t in (Fraction(3, 2), Fraction(2)):
        for n in range(2, 10):
            found = check(n, t, h)
            results.append(found)
            print(t, n, *(f"{found[k]:.8g}" for k in
                          ("gap", "entropy", "overlap", "variance_over_gap", "var_star_over_gap",
                           "residual_over_gap")), flush=True)
    path = Path(__file__).with_name("neutral.csv")
    if args.write:
        with path.open("w", encoding="utf-8", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(results[0]), lineterminator="\n")
            writer.writeheader()
            for result in results:
                writer.writerow({k: v if isinstance(v, (int, str)) else f"{v:.12g}"
                                 for k, v in result.items()})
    else:
        with path.open(encoding="utf-8", newline="") as stream:
            saved = list(csv.DictReader(stream))
        assert len(saved) == len(results)
        for old, new in zip(saved, results):
            assert old.keys() == new.keys()
            for name, value in new.items():
                if isinstance(value, (int, str)):
                    assert str(value) == old[name]
                elif name in {"star_err_over_gap", "outside_clean_norm", "residual",
                              "residual_over_gap", "largest_raw_residual"}:
                    assert max(value, float(old[name])) < (1e-5 if name == "residual_over_gap"
                                                           else 1e-8), (name, value)
                else:
                    assert np.isclose(value, float(old[name]), rtol=1e-7, atol=1e-13), (name, value)
    print(f"OK: {len(results)} neutral blocks")


if __name__ == "__main__":
    main()
