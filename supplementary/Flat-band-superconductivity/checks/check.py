"""Finite Bloch bands and the full fixed-(k,k) spectrum of arXiv:2506.18969, App. B."""

import csv
import os
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path

for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np


OUT = Path(__file__).resolve().parent
TOL = 2e-11
ANGLES = tuple(map(Fraction, ("0", "1/20", "1/3", "1/2", "1", "4/3", "7/3")))


def bloch(model, L, grid, theta):
    """Columns indexed by p. Row order is (cell R, orbital alpha)."""
    p = 2 * np.pi * grid / L
    x, y = (p + [theta / L, 0]).T
    if model == "I":
        # (B1): t1=1, t2=1/sqrt(2). The t5 term is scalar and drops out.
        t = np.exp(1j * np.pi / 4)
        b = -(t * (1 + np.exp(1j * (x + y))) + t.conj() * (np.exp(1j * x) + np.exp(1j * y)))
        z = -np.sqrt(2) * (np.cos(y) - np.cos(x))
    elif model == "II":
        a = np.cos(x) + np.cos(y)  # (B2): xi=t=1, mu=0
        b, z = -(np.sin(a) + 1j * np.cos(a)), np.zeros_like(x)
    else:
        raise ValueError(model)
    h = np.array([[z, b.conj()], [b, -z]]).transpose(2, 0, 1)
    u = np.linalg.eigh(h)[1][:, :, 0]
    phases = np.exp(1j * (grid @ p.T)) / L
    V = np.einsum("rp,pa->rap", phases, u).reshape(-1, L * L)
    np.testing.assert_allclose(V.conj().T @ V, np.eye(L * L), atol=TOL, rtol=0)
    return V


def wedge(L, k, grid):
    """Matrices c_j from wedge^k to wedge^(k-1), and all total momenta of (S,T)."""
    M = L * L
    basis = list(combinations(range(M), k))
    lower = {s: i for i, s in enumerate(combinations(range(M), k - 1))}
    C = np.zeros((M, len(lower), len(basis)))
    for col, s in enumerate(basis):
        for i, j in enumerate(s):
            C[j, lower[s[:i] + s[i + 1 :]], col] = (-1) ** i
    momenta = grid[np.array(basis)].sum(axis=1)
    q = (momenta[:, None] - momenta[None, :]) % L  # down label p carries momentum -p
    blocks = [np.where((q == Q).all(axis=2)) for Q in grid]
    return C, blocks


def densities(V, C, k):
    annihilator = np.einsum("xj,jrs->xrs", V, C)
    n = annihilator.conj().transpose(0, 2, 1) @ annihilator
    np.testing.assert_allclose(n.sum(axis=0), k * np.eye(n.shape[1]), atol=TOL, rtol=0)
    return n


def spectrum(up, down, blocks, probe, k, check_eta=False):
    """Keep every Q. Check both operators against their real-space actions."""
    M, d = len(up) // 2, up.shape[1]
    # Sum over R kills Q != Q'. In each Q use M times the two R=0 terms.
    u2, v2 = ((a[:2] @ a[:2]).sum(axis=0) for a in (up, down))
    values, quartic = [], []
    action, action4 = np.zeros_like(probe), np.zeros_like(probe)
    correction, eta_check = 0.0, None
    for S, T in blocks:
        if not len(S):
            continue
        s, t = np.ix_(S, S), np.ix_(T, T)
        h4 = -M * sum(u[s] * v[t] for u, v in zip(up[:2], down[:2]))
        shift = M / 2 * (u2[s] * (t[0] == t[1]) + v2[t] * (s[0] == s[1]))
        h = h4 + shift
        np.testing.assert_allclose(h, h.conj().T, atol=TOL, rtol=0)
        action[S, T], action4[S, T] = h @ probe[S, T], h4 @ probe[S, T]
        correction = max(correction, np.max(np.abs(np.linalg.eigvalsh(shift) - k / 2)))
        if check_eta and np.any(S == T):
            w, vec = np.linalg.eigh(h)
            eta = (S == T) / np.sqrt(d)
            assert abs(np.linalg.norm(eta) - 1) < TOL
            eta_check = (abs(eta @ vec[:, 0]), np.linalg.norm(h @ eta))
            values.extend(w)
        else:
            values.extend(np.linalg.eigvalsh(h))
        quartic.extend(np.linalg.eigvalsh(h4))

    # Independent check without a momentum selection rule or the expansion of (B3).
    for u, v in zip(up, down):
        delta = u @ probe - probe @ v.T
        action -= (u @ delta - delta @ v.T) / 2
        action4 += u @ probe @ v.T
    err = max(np.linalg.norm(action), np.linalg.norm(action4))
    assert len(values) == d * d and err < TOL
    return np.sort(values), min(quartic), correction, err, eta_check


def write(name, rows):
    with (OUT / name).open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: f"{v:.12g}" if isinstance(v, float) else v for k, v in row.items()})


def main():
    gaps, flux = [], []
    rng = np.random.default_rng(20261229)
    for model, L in product(("I", "II"), (2, 3)):
        grid = np.array(list(product(range(L), repeat=2)))
        for k in ((1, 2, 3) if L == 2 else (1, 2)):
            C, blocks = wedge(L, k, grid)
            d = C.shape[2]
            probe = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
            probe /= np.linalg.norm(probe)
            spectra = {}
            for angle in ANGLES:
                theta = float(angle) * np.pi
                v = bloch(model, L, grid, theta)
                up = densities(v, C, k)
                down = densities(bloch(model, L, grid, -theta).conj(), C, k)
                w, e4, corr, err, eta_check = spectrum(up, down, blocks, probe, k, check_eta=(angle == 0))
                spectra[angle] = w
                e0, zeros = w[0], int((abs(w) < TOL).sum())
                if angle == 0:
                    e40 = e4
                    gap = w[1] - w[0]
                    if k == 1:
                        pair_gap = gap
                    overlap, residual = eta_check
                    assert zeros == 1 and abs(overlap - 1) < TOL
                    assert residual < TOL and corr < TOL
                    gaps.append(dict(model=model, L=L, k=k, dim=d*d, zeros=zeros,
                                     eta_abs_overlap=overlap, eta_residual=residual,
                                     gap=gap, gap_minus_pair=gap-pair_gap,
                                     gap_over_pair=gap/pair_gap, L2_gap=L*L*gap))
                if angle.denominator == 1 or (model == "II" and L == 2):
                    assert abs(e0) < TOL
                else:
                    assert e0 > TOL
                if model == "II":
                    assert corr < TOL
                if model == "I" and L == 3 and angle == 1:
                    delta = -(4 * np.sqrt(2 / 5) - 4 / np.sqrt(13) - 1) / 18
                    assert abs(np.vdot(v[0], v[0]) - (0.5 + delta)) < TOL
                    assert e4 - e40 <= -2 * k * delta**2 + TOL
                # Control: opposite electron twists, i.e. time reversal at the same up parameter.
                opposite, _, _, err2, _ = spectrum(up, up.conj(), blocks, probe, k)
                assert abs(opposite[0]) < TOL
                flux.append(dict(model=model, L=L, k=k, theta_over_pi=str(angle), E=e0, zeros=zeros,
                                 E_opposite=opposite[0], E4=e4, E4_minus_E4_at_0=e4-e40,
                                 shift_error=corr, action_error=max(err, err2)))
            np.testing.assert_allclose(spectra[Fraction(1, 3)], spectra[Fraction(7, 3)], atol=TOL, rtol=0)
    write("gaps.csv", gaps)
    write("flux.csv", flux)
    print(f"Checked {len(gaps)} fixed-number sectors, {len(flux)} angle samples and opposite-twist controls.")
    print(f'Maximum action error: {max(r["action_error"] for r in flux):.3g}')


if __name__ == "__main__":
    main()
