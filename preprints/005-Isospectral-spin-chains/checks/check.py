"""Check isospectral open chains in the full colored word basis."""

import argparse
import csv
import os
from itertools import product
from pathlib import Path

for name in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[name] = "1"

import numpy as np
from scipy import sparse as sp


TABLE = Path(__file__).with_name("checks.csv")
TOL = 1e-10


def maxabs(x):
    return float(np.max(np.abs(x.data if sp.issparse(x) else x), initial=0))


def rotation(s, case):
    def phased_fourier(m):
        k = np.arange(m)
        return np.exp(1j * (2 * np.pi * np.outer(k, k) / m + k / 3)) / np.sqrt(m)

    if case == "bell":
        v = np.eye(s * s, dtype=complex)
        same = np.arange(s) * (s + 1)
        v[np.ix_(same, same)] = phased_fourier(s)
        return np.eye(s * s)[0], v
    k = np.arange(s * s)
    e = (1 + k) * np.exp(1j * k**2)
    return e / np.linalg.norm(e), phased_fourier(s * s)


def bond(s, t, e):
    """Alphabet 0,u1,...,us,d1,...,ds. The left site is most significant."""
    d = 2 * s + 1
    basis = np.eye(d * d, dtype=complex)
    peaks = basis[[a * d + s + b for a, b in product(range(1, s + 1), repeat=2)]]
    z, pair = basis[0], e @ peaks
    pud = peaks.T @ peaks

    def square(x):
        return np.outer(x, x.conj())

    h = square(z) + pud - square(z + t * pair) / (1 + t**2)
    alternative = pud - square(pair) + square(pair - t * z) / (1 + t**2)
    err = maxabs(h - alternative)
    for a in range(1, s + 1):
        h += square(basis[a * d] - t * basis[a]) / (1 + t**2)
        h += square(basis[s + a] - t * basis[(s + a) * d]) / (1 + t**2)
    return sp.csr_matrix(h), max(err, maxabs(h - h.conj().T), maxabs(h @ h - h))


def arc_unitary(n, s, v):
    """Construct each column by matching forward, even below height zero."""
    d = 2 * s + 1
    place = [d ** (n - 1 - i) for i in range(n)]
    rows, values, ptr = [], [], [0]
    for column, word in enumerate(product(range(d), repeat=n)):
        stack, terms = [], [(column, 1)]
        for j, x in enumerate(word):
            if 1 <= x <= s:
                stack.append(j)
            elif x > s and stack:
                i = stack.pop()
                a, b = word[i] - 1, x - s - 1
                entries = [((k // s - a) * place[i] + (k % s - b) * place[j], c)
                           for k, c in enumerate(v[:, a * s + b]) if c != 0]
                terms = [(r + delta, amp * c) for r, amp in terms for delta, c in entries]
        for r, amp in terms:
            rows.append(r)
            values.append(amp)
        ptr.append(len(rows))
    return sp.csc_matrix((values, rows, ptr), shape=(d**n, d**n)).tocsr()


def ground(n, s, t, e):
    """Use a backward scan independent of the forward matching in arc_unitary."""
    d = 2 * s + 1
    psi = np.zeros(d**n, dtype=complex)
    for r, word in enumerate(product(range(d), repeat=n)):
        pending, amp = [], 1
        for x in reversed(word):
            if x > s:
                pending.append(x - s - 1)
            elif x:
                if not pending:
                    break
                amp *= e[(x - 1) * s + pending.pop()]
            amp *= t ** len(pending)
        else:
            if not pending:
                psi[r] = amp
    return psi / np.linalg.norm(psi)


def height_law(n, t):
    # No color multiplicity in the independent enumeration of uncolored shapes.
    law = np.zeros((n + 1, n + 1))
    for shape in product((-1, 0, 1), repeat=n):
        height = np.cumsum((0,) + shape)
        if height[-1] == 0 and min(height) >= 0:
            law[np.arange(n + 1), height] += t ** (2 * sum(height))
    return law / law.sum(axis=1, keepdims=True)


def entropy(p):
    p = p[p > 0]
    return float(-p @ np.log(p))


def schmidt(n, s, law, e, psi):
    d = 2 * s + 1
    roots = np.linalg.svd(e.reshape(s, s), compute_uv=False)**2
    pair_entropy = entropy(roots)
    weights = [np.ones(1)]
    for _ in range(n // 2):
        weights.append(np.kron(weights[-1], roots))
    spectrum_err = entropy_err = 0.0
    for cut, p in enumerate(law):
        actual = np.linalg.svd(psi.reshape(d**cut, -1), compute_uv=False)**2
        expected = np.concatenate([p[h] * weights[h] for h in np.flatnonzero(p)])
        expected = np.pad(expected, (0, len(actual) - len(expected)))
        spectrum_err = max(spectrum_err, maxabs(np.sort(actual) - np.sort(expected)))
        predicted = entropy(p) + p @ np.arange(n + 1) * pair_entropy
        entropy_err = max(entropy_err, abs(entropy(actual) - predicted))
        if cut == n // 2:
            half = entropy(actual)
    return pair_entropy, half, spectrum_err, entropy_err


def spectra(h, psi, steps, charges, same_color):
    """Independent diagonalization of the two physical Hamiltonians."""
    n = steps.shape[1]
    a, b = steps[:, (n - 1) // 2], steps[:, n // 2]
    eigenvalues, correlations = [], []
    err = 0.0
    for operator, state in zip(h, psi):
        w, vecs = np.linalg.eigh(operator.toarray())
        eigenvalues.append(w)
        nullity = np.count_nonzero(abs(w) < TOL)
        assert w[0] >= -TOL and nullity == 1 and w[1] > TOL
        vector = vecs[:, 0]
        err = max(err, np.linalg.norm(vector - np.vdot(state, vector) * state))
        # Gibbs two-point function at beta=1, real time tau=0.7.
        x = vecs.conj().T @ (a[:, None] * vecs)
        y = vecs.conj().T @ (b[:, None] * vecs)
        phase = np.exp(0.7j * w)
        boltzmann = np.exp(-w)
        correlations.append(((boltzmann * phase) @ (x * y.T) @ phase.conj()) / boltzmann.sum())
    result = dict(nullity=nullity, gap=eigenvalues[0][1], eigenvector_err=err,
                  spectrum_err=maxabs(eigenvalues[0] - eigenvalues[1]),
                  dynamic_err=abs(correlations[0] - correlations[1]), sector_err=None)
    if same_color:
        err = 0.0
        for charge in np.unique(charges, axis=0):
            idx = np.flatnonzero(np.all(charges == charge, axis=1))
            left, right = [np.linalg.eigvalsh(op[idx, :][:, idx].toarray()) for op in h]
            err = max(err, maxabs(left - right))
        result["sector_err"] = err
    return result


def check(n, s, t, case):
    d, dim = 2 * s + 1, (2 * s + 1)**n
    e, v = rotation(s, case)
    colors = e, v @ e
    u = arc_unitary(n, s, v)
    words = np.indices((d,) * n).reshape(n, -1).T
    steps = np.array([0] + [1] * s + [-1] * s)[words]
    charges = np.stack([((words == a).sum(axis=1) - (words == a + s).sum(axis=1))
                        for a in range(1, s + 1)], axis=1)
    r, c, data = sp.find(u)
    assert np.array_equal(steps[r], steps[c])
    qcomm = maxabs((charges[r] - charges[c]) * data[:, None])
    if case == "bell" or n == 1:
        assert qcomm == 0
    else:
        assert qcomm > 0.1
    bonds, local = zip(*(bond(s, t, color) for color in colors))
    psi = [ground(n, s, t, color) for color in colors]
    identity = [sp.eye(d**k, format="csr") for k in range(n + 1)]
    left = sp.diags((steps[:, 0] == -1).astype(float))
    right = sp.diags((steps[:, -1] == 1).astype(float))
    terms = [(left, left), (right, right)]
    for j in range(n - 1):
        terms.append(tuple(sp.kron(sp.kron(identity[j], b, format="csr"), identity[n - j - 2],
                                   format="csr") for b in bonds))
    intertwine = max(maxabs(y @ u - u @ x) for x, y in terms)
    zero = max(np.linalg.norm(x @ state) for pair in terms for x, state in zip(pair, psi))
    law = height_law(n, t)
    half = law[n // 2]
    a, b = [schmidt(n, s, law, color, state) for color, state in zip(colors, psi)]
    row = dict(case=case, s=s, N=n, t=t, dim=dim, local_err=max(local),
               unitary_err=maxabs(u.conj().T @ u - identity[n]), Q_comm=qcomm,
               intertwine_err=intertwine, ground_err=zero, map_err=np.linalg.norm(u @ psi[0] - psi[1]),
               schmidt_err=max(a[2], b[2]), entropy_err=max(a[3], b[3]), H_height=entropy(half),
               mean_height=half @ np.arange(n + 1), S_pair0=a[0], S_pair1=b[0],
               S_half0=a[1], S_half1=b[1])
    if n <= 4:
        h = [sum(ops).tocsr() for ops in zip(*terms)]
        if case == "bell":
            for op in h:
                i, j, _ = sp.find(op)
                assert np.array_equal(charges[i], charges[j])
        row.update(spectra(h, psi, steps, charges, case == "bell"))
    for key, value in row.items():
        if key.endswith("_err") and value is not None:
            assert value < TOL, (case, s, n, key, value)
    return row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="replace checks.csv after passing")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    rows = [check(n, s, t, case) for s, lengths, t in [(2, range(1, 7), 1.4), (3, [3], 1.25)]
            for n in lengths for case in ("bell", "dense")]
    if args.write:
        with TABLE.open("w", encoding="utf-8", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
            writer.writeheader()
            writer.writerows({k: format(v, ".12g") if isinstance(v, float) else v
                              for k, v in row.items()} for row in rows)
    with TABLE.open(encoding="utf-8", newline="") as stream:
        reader = csv.DictReader(stream)
        assert reader.fieldnames == list(rows[0])
        for old, new in zip(reader, rows, strict=True):
            for key, text in old.items():
                value = new.get(key)
                if isinstance(value, float):
                    assert abs(float(text) - value) < TOL, (key, text, value)
                else:
                    assert text == ("" if value is None else str(value)), (key, text, value)
    print(f"OK: {len(rows)} cases, {sum('nullity' in r for r in rows)} full spectrum comparisons.")
    for k in rows[0]:
        if k.endswith("_err"):
            print(f"{k:18} {max(r[k] for r in rows if r.get(k) is not None):.4g}")


if __name__ == "__main__":
    main()
