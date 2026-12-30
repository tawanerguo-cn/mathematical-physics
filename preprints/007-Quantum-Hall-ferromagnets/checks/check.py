"""Finite-sphere Coulomb spectra in units of g.  Requires Python >=3.10 and NumPy."""

import argparse
import csv
import os
from collections import Counter, defaultdict
from dataclasses import dataclass
from fractions import Fraction
from itertools import combinations, product
from math import comb, factorial as fac, fsum, sqrt
from pathlib import Path

for var in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[var] = "1"
import numpy as np


HERE = Path(__file__).resolve().parent
CLUSTER = 1e-9
ATOL = 1e-10


def check(ok, detail):
    if not ok:
        raise ValueError(detail)


def form_factor(m, a, c, ell):
    """Orbital matrix element of the q=a-c term of the addition theorem."""
    q = abs(a - c)
    if q > ell:
        return 0.0
    # Differentiate the shifted Legendre polynomial before beta integration.
    # Everything except the normalization square root stays rational.
    y = m - min(a, c)
    value = Fraction()
    for k in range(q, ell + 1):
        x = max(a, c) + k - q
        coef = (-1)**(ell - k + q) * comb(ell, k) * comb(ell + k, k)
        value += coef * Fraction(fac(k) * fac(x) * fac(y), fac(k - q) * fac(x + y + 1))
    norm2 = comb(m, a) * comb(m, c) * fac(ell - q) / fac(ell + q)
    return (m + 1) * sqrt(norm2) * float(value)


def coulomb(m):
    """Unsymmetrized <a,b|ell_B / chord|c,d>, with no spin indices."""
    M = m + 1
    f = np.array([[[form_factor(m, a, c, ell) for ell in range(M)]
                   for c in range(M)] for a in range(M)])
    v = np.zeros((M,) * 4)
    for a, b, c in product(range(M), repeat=3):
        d = a + b - c
        if 0 <= d < M:
            v[a, b, c, d] = sqrt(2 / m) * (f[a, c] @ f[b, d])
    return v


def scattering(v):
    """Coefficients multiplying c^+_p c^+_q c_s c_r for p<q and r<s."""
    M = len(v)
    groups = defaultdict(list)
    for p, q in combinations(range(2 * M), 2):
        groups[p // M + q // M, p % M + q % M].append((p, q))
    terms = defaultdict(list)
    for pairs in groups.values():
        for (r, s), (p, q) in product(pairs, repeat=2):
            # Sorted indices group the spins, so the direct term always survives.
            u = v[p % M, q % M, r % M, s % M]
            if p // M == q // M:
                u -= v[p % M, q % M, s % M, r % M]
            terms[r, s].append((p, q, u))
    return terms


def pair_sign(state, p, q):
    # Parity of the occupied slots strictly between p and q.
    return (-1)**((state & ((1 << q) - (2 << p))).bit_count())


def block_eigenvalues(basis, terms):
    masks = [sum(1 << i for i in occ) for occ in basis]
    index = {state: j for j, state in enumerate(masks)}
    H = np.zeros((len(basis), len(basis)))
    for j, occ in enumerate(basis):
        for r, s in combinations(occ, 2):
            rest = masks[j] ^ (1 << r) ^ (1 << s)
            sign = pair_sign(rest, r, s)
            for p, q, u in terms[r, s]:
                pair = (1 << p) | (1 << q)
                if rest & pair == 0:
                    H[index[rest | pair], j] += sign * pair_sign(rest, p, q) * u
    check(np.max(np.abs(H - H.T)) < ATOL, "non-Hermitian block")
    return np.linalg.eigvalsh(H)


@dataclass
class Level:
    energy: float
    # Keys are (2S,2L), values count distinct copies of this representation.
    reps: dict

    @property
    def degeneracy(self):
        return sum(n * (s + 1) * (l + 1) for (s, l), n in self.reps.items())


def spectrum(m, N, terms):
    M = m + 1
    blocks = defaultdict(list)
    for occ in combinations(range(2 * M), N):
        sz = sum(1 if i < M else -1 for i in occ)
        lz = sum(2 * (i % M) - m for i in occ)
        if sz >= 0 and lz >= 0:
            blocks[sz, lz].append(occ)
    weights = sorted((e, sz, lz) for (sz, lz), basis in blocks.items()
                     for e in block_eigenvalues(basis, terms))
    levels = []
    start = 0
    while start < len(weights):
        end = start + 1
        while end < len(weights) and weights[end][0] - weights[start][0] < CLUSTER:
            end += 1
        cluster = weights[start:end]
        counts = Counter((sz, lz) for _, sz, lz in cluster)
        reps = {}
        for s, l in counts:
            n = counts[s, l] - counts[s + 2, l] - counts[s, l + 2] + counts[s + 2, l + 2]
            check(n >= 0, (m, N, s, l, "negative multiplicity"))
            if n:
                reps[s, l] = n
        reconstructed = Counter()
        for (s, l), n in reps.items():
            for weight in product(range(s, -1, -2), range(l, -1, -2)):
                reconstructed[weight] += n
        check(counts == reconstructed, (m, N, "incomplete multiplet"))
        energy = fsum(e for e, _, _ in cluster) / len(cluster)
        levels.append(Level(energy, reps))
        start = end
    check(sum(t.degeneracy for t in levels) == comb(2 * M, N), (m, N, "dimension"))
    return levels, max(map(len, blocks.values()))


def run():
    summary, spectra = [], []
    errors = Counter()
    for m in range(1, 7):
        M = m + 1
        v = coulomb(m)
        terms = scattering(v)
        # All three spectra are computed before comparison with analytic values.
        data = [spectrum(m, N, terms) for N in (M - 1, M, M + 1)]
        minus, neutral, plus = (levels for levels, _ in data)
        em, e0, ep = (levels[0].energy for levels in (minus, neutral, plus))
        gap = neutral[1].energy - e0
        direct = M * sqrt(2 / m)
        beta = 2 * 4**m * fac(m)**2 / fac(2 * m + 1)
        exchange = M * beta / sqrt(2 * m)
        expected = exchange / (m + 2)
        shift = 2 * direct - exchange

        def compare(name, a, b):
            diff = float(np.max(np.abs(a - b)))
            errors[name] = max(diff, errors[name])
            check(diff < ATOL, (m, name, diff))

        compare("direct", np.einsum("abcb->ac", v), direct * np.eye(M))
        compare("exchange", np.einsum("abbc->ac", v), exchange * np.eye(M))
        compare("filled", e0, M * (direct - exchange) / 2)
        compare("spin_wave", gap, expected)
        check(neutral[0].reps == {(M, 0): 1}, (m, "neutral ground", neutral[0]))
        check(neutral[1].reps == {(M - 2, 2): 1}, (m, "neutral first", neutral[1]))
        check(len(minus) == len(plus), (m, "particle-hole level count"))
        for a, b in zip(minus, plus):
            check(a.reps == b.reps, (m, "particle-hole multiplets"))
            compare("particle_hole", b.energy - a.energy, shift)
        for N, (levels, _) in enumerate(data, M - 1):
            mean = fsum(t.energy * t.degeneracy for t in levels) / comb(2 * M, N)
            compare("trace_mean", mean, comb(N, 2) * M * shift / comb(2 * M, 2))
            for k, t in enumerate(levels):
                for (s, l), n in sorted(t.reps.items()):
                    spectra.append(dict(m=m, N=N, level=k, energy=t.energy,
                                        excitation=t.energy - levels[0].energy,
                                        twice_S=s, twice_L=l, copies=n,
                                        states=n * (s + 1) * (l + 1)))
        summary.append(dict(m=m, M=M, E_minus=em, E_neutral=e0, E_plus=ep,
                            deg_minus=minus[0].degeneracy, deg_neutral=neutral[0].degeneracy,
                            deg_plus=plus[0].degeneracy, charge_gap=ep + em - 2 * e0,
                            neutral_gap=gap, first_deg=neutral[1].degeneracy,
                            spin_wave=expected, max_block=max(dim for _, dim in data)))
    print("max absolute errors:", dict(errors))
    return {"checks.csv": summary, "spectra.csv": spectra}


def archive(name, rows, write):
    path = HERE / name
    if write:
        with path.open("w", encoding="utf-8", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
            writer.writeheader()
            for row in rows:
                writer.writerow({k: format(v, ".15g") if isinstance(v, float) else v
                                 for k, v in row.items()})
    with path.open(encoding="utf-8", newline="") as stream:
        reader = csv.DictReader(stream)
        check(reader.fieldnames == list(rows[0]), (name, "header"))
        for line, (saved, row) in enumerate(zip(reader, rows, strict=True), 2):
            for key, value in row.items():
                ok = (abs(float(saved[key]) - value) < ATOL if isinstance(value, float)
                      else saved[key] == str(value))
                check(ok, (name, line, key, saved[key], value))
    print(f"verified {name}: {len(rows)} rows")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="regenerate both tables")
    args = parser.parse_args()
    for name, rows in run().items():
        archive(name, rows, args.write)
