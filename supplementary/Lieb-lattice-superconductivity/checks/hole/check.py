"""单空穴的三带二阶能量。默认在内存中复算，只有 --write 会改写 CSV。"""

import argparse
import csv
import os
from pathlib import Path
from time import perf_counter

for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np


HERE = Path(__file__).resolve().parent
TAU = 2 * np.pi
WIDTH = 3 / (32 * np.sqrt(2))


def check(error, tol, name):
    if not 0 <= error <= tol:
        raise ArithmeticError(f"{name}: {error!r} exceeds {tol}")


def orbitals(L, r):
    """从实空间三带跃迁求各动量块。列按带、动量排序。"""
    m = L**2
    cells = np.indices((L, L)).reshape(2, m).T
    h = np.zeros((m, 3, m, 3))
    for z, (x, y) in enumerate(cells):
        h[z, 0, z, 1:] = 1
        h[z, 0, (x + 1) % L * L + y, 1] = r
        h[z, 0, x * L + (y + 1) % L, 2] = r
    h = h.reshape(3 * m, 3 * m)
    h = h + h.T
    waves = np.exp(1j * (TAU / L) * (cells @ cells.T)) / L
    basis = np.kron(waves, np.eye(3)).reshape(3 * m, m, 3).transpose(1, 0, 2)
    energies, vecs = np.linalg.eigh(basis.conj().transpose(0, 2, 1) @ h @ basis)
    v = (basis @ vecs).transpose(1, 2, 0).reshape(3 * m, 3 * m)
    e = energies.T.ravel()
    check(np.linalg.norm(v.conj().T @ v - np.eye(3 * m)), 1e-12, "orthonormality")
    check(np.linalg.norm(h @ v - v * e), 1e-12, "orbital residual")
    check(max(abs(e[m:2*m])), 1e-12, "flat band")
    return cells, v, e


def slater(L, r):
    """不预筛动量，逐一计算中心化密度到所有可达行列式的矩阵元。"""
    m = L**2
    cells, v, e = orbitals(L, r)

    def transitions(occ):
        src, dst = np.nonzero(occ[:, None] & ~occ[None, :])
        w = v[:, occ]
        density = np.sum(abs(w)**2, axis=1) - 0.5
        rows = np.vstack((density, (v[:, dst].conj() * v[:, src]).T))
        cost = np.r_[0, e[dst] - e[src]]
        change = np.vstack(([0, 0], cells[dst % m] - cells[src % m])) % L
        phase = []
        for axis in (0, 1):
            translated = np.roll(w.reshape(L, L, 3, -1), 1, axis=axis).reshape(w.shape)
            phase.append(np.linalg.det(w.conj().T @ translated))
        return rows, cost, change, np.array(phase)

    down, ed, kd, td = transitions(np.arange(3 * m) < m)

    def terms(hole=None):
        occ = np.arange(3 * m) < 2 * m
        if hole is not None:
            occ[m + hole] = False
        up, eu, ku, tu = transitions(occ)
        amp = up @ down.T
        cost = eu[:, None] + ed
        first = amp[0, 0].real
        amp[0, 0] = 0
        # 未激发、单自旋跃迁和两自旋同时跃迁共用这张表。
        positive = cost > 1e-10
        check(np.linalg.norm(amp[~positive]), 1e-12, "other free ground states")
        code_up = ku @ [L, 1]
        code_down = (-kd % L) @ [L, 1]
        check(np.linalg.norm(amp[code_up[:, None] != code_down]), 1e-12, "momentum")
        second = -np.sum(abs(amp[positive])**2 / cost[positive])
        return first, second, tu * td

    v1, v2, tv = terms()
    check(abs(v1 + m / 8), 1e-12, "vacuum V")
    check(max(abs(tv - 1)), 1e-12, "vacuum translation")
    for hole, (a, b) in enumerate(cells):
        h1, h2, th = terms(hole)
        phase_error = max(abs(th / tv - np.exp(1j * (TAU / L) * cells[hole])))
        check(phase_error, 1e-12, "translation of the hole")
        check(abs(h1 - v1 - 0.25), 1e-12, "linear term")
        yield dict(L=L, r=r, a=a, b=b, first=h1 - v1, vac2=v2, hole2=h2,
                   xi_slater=h2 - v2, phase_error=phase_error)


def dispersion(L, r, order=None):
    """独立从平带边投影和传播核计算。order 为空时逐项解析积分。"""
    x, y = 1 + r * np.exp(1j * (TAU / L) * np.indices((L, L)))
    s = abs(x)**2 + abs(y)**2
    E = np.sqrt(s)
    P = np.array([[abs(y)**2, -y * x.conj()], [-x * y.conj(), abs(x)**2]]) / s
    B = (np.eye(2)[:, :, None, None] - P) / 2

    def fourier(z):
        coeff = np.fft.fft2(z, norm="forward")
        check(np.max(abs(coeff.imag)), 1e-13, "real Fourier coefficients")
        return coeff.real

    F = fourier(P)
    A = F**2 * fourier(B / E)
    if order is None:
        # C[α,β,R,p] = exp(-ipR) B[α,β,p]/M。平方项中两因子不取复共轭。
        R = np.indices((L, L)).reshape(2, -1)
        phase = np.exp(-1j * (TAU / L) * (R.T @ R)) / L**2
        C = B.reshape(2, 2, 1, -1) * phase
        denom = E.ravel()[:, None] + E.ravel()
        pair = np.sum((C @ (1 / denom)) * C, axis=-1).reshape(F.shape)
        check(np.max(abs(pair.imag)), 1e-13, "pair integral")
        A += F * pair.real
    else:
        nodes, weights = np.polynomial.legendre.leggauss(order)
        half = 12 / (np.sqrt(2) * (1 - r))
        for node, weight in zip(nodes, weights, strict=True):
            D = fourier(B * np.exp(-half * (1 + node) * E))
            A += half * weight * F * D**2

    def contract(Ak):
        trace = np.einsum("ijxy,jixy->xy", P, Ak)
        check(np.max(abs(trace.imag)), 1e-13, "real dispersion")
        return np.mean(1 / E) / 32 - trace.real

    xi = contract(np.fft.ifft2(A, norm="forward"))
    reversed_sign = contract(np.fft.fft2(A))
    return xi, reversed_sign


def finite(L, r):
    xi, reversed_sign = dispersion(L, r)
    quadrature, _ = dispersion(L, r, 88)
    check(np.max(abs(xi - quadrature)), 2e-13, "quadrature vs analytic integral")
    if L >= 3 and np.max(abs(xi - reversed_sign)) < 1e-6:
        raise ArithmeticError("sample cannot distinguish Fourier signs")
    for row in slater(L, r):
        k = row["a"], row["b"]
        error = abs(row["xi_slater"] - xi[k])
        check(error, 2e-12, "Slater vs Fourier")
        yield dict(**row, xi_kernel=xi[k], error=error, reversed=reversed_sign[k],
                   quadrature_error=abs(xi[k] - quadrature[k]))


def extrema(L, r, order):
    """奇数网格上的实三角插值。从所有八邻域极值出发做无约束二维牛顿迭代。"""
    xi, _ = dispersion(L, r, order)
    check(np.max(abs(xi - xi.T)), 1e-13, "exchange")
    c = np.fft.fft2(xi, norm="forward").ravel()
    check(max(abs(c.imag)), 1e-13, "inversion")
    c = c.real
    w = np.rint(np.fft.fftfreq(L) * L)
    R = np.array(np.meshgrid(w, w, indexing="ij")).reshape(2, -1)

    def value(k):
        a = k @ R
        z = c * np.cos(a)
        return z.sum(), -R @ (c * np.sin(a)), -(R * z) @ R.T

    def refine(sign):
        z = sign * xi
        mask = np.ones_like(z, dtype=bool)
        for i in (-1, 0, 1):
            for j in (-1, 0, 1):
                mask &= z <= np.roll(z, (i, j), axis=(0, 1))
        roots = []
        for seed in np.argwhere(mask):
            k = (TAU / L) * seed
            for _ in range(20):
                _, grad, hess = value(k)
                step = np.linalg.solve(hess, grad)
                k -= step
                if max(abs(step)) < 1e-12:
                    break
            k = (k + np.pi) % TAU - np.pi
            f, grad, hess = value(k)
            check(max(abs(grad)) / r**2, 1e-12, "stationarity")
            if np.linalg.eigvalsh(sign * hess)[0] <= 0:
                raise ArithmeticError("wrong curvature")
            if all(max(abs(k - old[0])) > 1e-6 for old in roots):
                roots.append((k, f, np.linalg.eigvalsh(hess)))
        if not roots or min(sign * row[1] for row in roots) > np.min(z) + 1e-14:
            raise ArithmeticError("refinement missed the grid extremum")
        return sorted(roots, key=lambda row: row[0][0])

    (km, fm, _), (kp, fp, eig) = refine(1)
    (kmax, top, _), = refine(-1)
    check(max(abs(kmax)), 1e-8, "maximum at the origin")
    check(max(abs(km + kp)), 1e-6, "opposite minima")
    check(abs(fm - fp), 1e-13, "equal minima")
    check(abs(kp.sum()), 1e-6, "anti-diagonal")
    q = (kp[0] - kp[1]) / 2
    return dict(L=L, order=order, r=r, kx=kp[0], ky=kp[1], q=q, shift=(q - np.pi/2)/r,
                xi_min=fp, xi_max=top, width=top - fp, width_ratio=(top - fp)/(WIDTH*r**2),
                soft=eig[0], hard=eig[1])


def meshes():
    rows = []
    for r in (0.01, 0.02, 0.04, 0.08, 0.16, 0.32, 0.5):
        lo = extrema(41, r, 44)
        hi = extrema(65, r, 64)
        for key in ("q", "width_ratio"):
            check(abs(lo[key] - hi[key]), 1e-8, f"mesh convergence: {key}")
        rows.extend((lo, hi))
    for key in ("shift", "width_ratio"):
        errors = abs(np.array([row[key] for row in rows[1::2]]) - 1)
        if not (np.all(np.diff(errors) > 0) and errors[0] < 5e-4):
            raise ArithmeticError(f"unexpected small-r limit: {key}")
    return rows


def compare(name, rows, write):
    path = HERE / name
    if write:
        with path.open("w", encoding="utf-8", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
    with path.open(encoding="utf-8", newline="") as stream:
        saved = csv.DictReader(stream)
        if saved.fieldnames != list(rows[0]):
            raise ValueError(f"unexpected header in {name}")
        for i, (record, row) in enumerate(zip(saved, rows, strict=True), 2):
            if None in record or None in record.values():
                raise ValueError(f"{name}:{i}: wrong column count")
            for key, value in row.items():
                tol = {"kx": 1e-6, "ky": 1e-6, "q": 1e-9, "shift": 1e-7,
                       "width_ratio": 1e-9}.get(key, 2e-12)
                check(abs(float(record[key]) - value), tol, f"{name}:{i}:{key}")
    print(f"{name}: {len(rows)} rows verified")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="重写并回读两张表")
    args = parser.parse_args()
    start = perf_counter()
    small = [row for L in (2, 3, 4) for r in (0.1, 0.4, 0.8) for row in finite(L, r)]
    large = meshes()
    compare("finite.csv", small, args.write)
    compare("extrema.csv", large, args.write)
    print(f"Max Slater error: {max(row['error'] for row in small):.4g}")
    print(f"Total: {perf_counter() - start:.2f} s")
