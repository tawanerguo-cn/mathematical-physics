"""Single-pair Fourier blocks, their first star and the long-wave coefficients.

Run with Python 3 and NumPy. The real-space FFT works in the periodic basis,
whereas the independent derivative check uses a doubled momentum period.
Energies and curvatures below are in units of g = |U|.
"""

import csv
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
AXES = (0, 1)
TOL = 2e-12


def grid(L, period=2 * np.pi):
    return np.meshgrid(period * np.arange(L) / L, period * np.arange(L) / L, indexing="ij")


def bloch(model, x, y):
    """(B1) or (B2) without the identity term. Return P_AA, P_BA, P_BB."""
    if model == "I":
        t = np.exp(1j * np.pi / 4)
        w = -(t * (1 + np.exp(1j * (x + y))) + t.conjugate() * (np.exp(1j*x) + np.exp(1j*y)))
        z = np.sqrt(2) * (np.cos(x) - np.cos(y))
    else:
        alpha = np.cos(x) + np.cos(y)
        w = -np.sin(alpha) - 1j * np.cos(alpha)
        z = np.zeros_like(x)
    norm = np.sqrt(abs(w)**2 + z**2)
    return np.stack(((1 - z / norm) / 2, -w / (2 * norm), (1 + z / norm) / 2), axis=-1)


def dephased_vector(model, x, y):
    P = bloch(model, x, y)
    off = P[..., 1] * (np.exp(-0.5j * (x + y)) if model == "I" else 1)
    return np.stack((-2*off.real, -2*off.imag, 1 - 2*P[..., 0].real), axis=-1)


def coefficients(model):
    if model == "II":
        return 1/16, -7/768, -1/64
    # <S^-1> and <S^-2> from the central binomial expansion, S = 6 + X + Y.
    b = 1.0
    J, Q = 0.0, 0.0
    for j in range(32):
        J += b / 6
        Q += (2*j + 1) * b / 36
        b *= ((2*j + 1) / (6*j + 6))**2
    return J/4, -(39*Q/2 - 7*J/4)/96, -(29*Q/2 - 9*J/4)/16


def verify_derivatives(model, expected):
    N = 160
    n = dephased_vector(model, *grid(N, 4*np.pi))
    weight = (abs(np.fft.fft2(n, axes=AXES) / N**2)**2).sum(axis=-1)
    k = np.fft.fftfreq(N, d=2/N)
    x, y = np.meshgrid(k, k, indexing="ij")
    values = ((weight * x**2).sum()/8, -(weight * x**4).sum()/96,
              -(weight * x**2 * y**2).sum()/16)
    np.testing.assert_allclose(values, expected, atol=1e-14, rtol=0)
    return np.max(np.abs(np.subtract(values, expected)))


def curvature(model, L, x, y):
    """Check d²E/dA² in the full zero-momentum block, also for odd L."""
    def energy(A):
        def lower(shift):
            aa, ba, bb = bloch(model, x + shift, y).reshape(-1, 3).T
            P = np.stack((aa, ba.conj(), ba, bb), axis=1).reshape(-1, 2, 2)
            return np.linalg.eigh(P)[1][..., -1]
        up, down = lower(A), lower(-A)
        one_body = sum(abs(u)**2 @ (abs(u)**2).mean(axis=0) for u in (up, down)) / 2
        V = up.conj() * down / L
        return np.linalg.eigvalsh(np.diag(one_body) - V @ V.conj().T)[0]

    step = 0.002
    response = (16*energy(step) - energy(2*step) - 15*energy(0)) / (6*step**2)
    if model == "I":
        X, Y = np.cos(2*x), np.cos(2*y)
        S = 6 + X + Y
        expected = ((2 - X - np.cos(x)*np.cos(y)) / S - (1-X**2) / S**2).mean()
    else:
        expected = (np.sin(x)**2).mean()
    np.testing.assert_allclose(response, expected, rtol=0, atol=2e-8)
    return abs(response - expected)


def scan(model, L, coeffs):
    x, y = grid(L)
    P = bloch(model, x, y)
    K = np.fft.fft2(P, axes=AXES) / L**2
    h = np.fft.ifft2(abs(K)**2, axes=AXES) * L**2
    np.testing.assert_allclose(h[..., 0], h[..., 2].real, rtol=0, atol=TOL)
    a, b = h[..., 0].real, h[..., 1]
    low, high = 0.5 - a - abs(b), 0.5 - a + abs(b)
    assert abs(low[0, 0]) < TOL
    positive = np.concatenate((low.ravel()[1:], high.ravel()))
    gap = positive.min()
    mult = int(np.count_nonzero(abs(positive-gap) < TOL))
    assert gap > TOL and abs(gap-low[1, 0]) < TOL
    assert mult == (4 if L > 2 else {"I": 5, "II": 2}[model])
    if L >= 3:
        assert set(map(tuple, np.argwhere(abs(low-gap) < TOL))) == {
            (1, 0), (L-1, 0), (0, 1), (0, L-1)}
        s = np.sin(x/2)**2 + np.sin(y/2)**2
        if model == "I":
            assert (low + TOL >= (7/48) * s).all()
            assert gap <= (7/24)*s[1, 0] + TOL
        else:
            assert (low + TOL >= np.sin(1)**2 * s / 8).all()

    samples = np.ndindex(L, L) if L <= 8 else ((1, 0), (1, 1), (L//2, L//2), (L-1, 1))
    n = dephased_vector(model, x, y)
    error = 0.0
    for i, j in samples:
        corr = (np.roll(P, (-i, -j), axis=AXES) * P.conj()).mean(axis=AXES)
        error = max(error, abs(corr-h[i, j]).max())
        if model == "I" or L >= 3:
            q = 2*np.pi * ((np.array([i, j]) + L//2) % L - L//2) / L
            shifted = dephased_vector(model, x+q[0], y+q[1])
            trial = np.sum((shifted-n)**2, axis=-1).mean() / 8
            error = max(error, abs(trial-low[i, j]))
    assert error < TOL
    A, B, _ = coeffs
    p, r = (2*np.pi)**2 * A, (2*np.pi)**4 * B
    return dict(model=model, L=L, gap_over_g=gap, multiplicity=mult, L2_gap=L**2*gap,
                leading=p, L4_after_leading=L**2*(L**2*gap-p), quartic=r), error


def main():
    rows = []
    small = {}
    with (HERE.parent / "gaps.csv").open(encoding="utf-8", newline="") as f:
        for row in csv.DictReader(f):
            if row["k"] == "1":
                small[row["model"], int(row["L"])] = float(row["gap"])
    for model in ("I", "II"):
        coeffs = coefficients(model)
        derr = verify_derivatives(model, coeffs)
        cerr = max(curvature(model, L, *grid(L)) for L in (2, 3, 4, 5))
        max_error = 0.0
        for L in (2, 3, 4, 5, 6, 7, 8, 9, 12, 15, 16, 24, 32, 48, 64, 96, 128):
            row, err = scan(model, L, coeffs)
            if L <= 3:
                assert abs(row["gap_over_g"] - small[model, L]) < TOL
            rows.append(row)
            max_error = max(max_error, err)
        print(f"{model}: A, B, C = {coeffs}")
        print(f"  block/trial error {max_error:.3g}, derivative error {derr:.3g}, curvature error {cerr:.3g}")
    with (HERE / "gaps.csv").open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: f"{v:.14g}" if isinstance(v, float) else v for k, v in row.items()})


if __name__ == "__main__":
    main()
