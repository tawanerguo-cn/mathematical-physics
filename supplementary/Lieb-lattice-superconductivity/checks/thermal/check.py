"""复算 SU(2) 重数、八自旋热迹和周期理想玻色气体。默认只读。"""

import argparse
from collections import Counter, defaultdict
import csv
import math
import os
from pathlib import Path
from time import perf_counter

for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np
from scipy.special import ellipe, ellipk, spence


HERE = Path(__file__).resolve().parent
PI = math.pi
CUTOFF = 42


def require(ok, detail):
    if not ok:
        raise ArithmeticError(detail)


def merge(child, keep=None):
    """合并两份 {粒子数: {两倍自旋: 约化重数}}。也允许重数带热权。"""
    diff = defaultdict(Counter)
    for n, left in child.items():
        for p, right in child.items():
            if n > p or (keep is not None and n + p not in keep):
                continue
            delta = diff[n + p]
            for j, a in left.items():
                for k, b in right.items():
                    # 每对表示把相同的量加到 |j-k|, |j-k|+2, ..., j+k。
                    v = a * b * (1 if n == p else 2)
                    delta[abs(j - k)] += v
                    delta[j + k + 2] -= v
    result = {}
    for n, delta in diff.items():
        row = {}
        total = 0
        for j in range(n % 2, max(delta), 2):
            total += delta[j]
            if total:
                row[j] = total
        result[n] = row
    return result


def counts():
    # 单胞三轨道的局域 Fock 空间，以及每盒仅保留一个三重态的独立样本。
    fock = {0: {0: 1}, 1: {1: 3}, 2: {0: 6, 2: 3}, 3: {1: 8, 3: 1},
            4: {0: 6, 2: 3}, 5: {1: 3}, 6: {0: 1}}
    triplet = {2: {2: 1}}
    for boxes in (4, 16, 64):
        orbitals = 3 * boxes
        charges = range(orbitals - 1, orbitals + 2)
        fock = merge(merge(fock), charges if boxes == 64 else None)
        triplet = merge(merge(triplet))
        samples = [(n, fock[n]) for n in charges] + [(2 * boxes, triplet[2 * boxes])]
        for n, row in samples:
            pure = n == 2 * boxes
            model = "triplet" if pure else "fock"
            dimension = 3**boxes if pure else math.comb(2 * orbitals, n)
            full = sum((j + 1) * copies for j, copies in row.items())
            require(full == dimension, (model, boxes, n, "full trace"))
            top = 2 * boxes if pure else min(n, 2 * orbitals - n)
            cg = 0
            for mu in range(top, -1, -2):
                cg += row.get(mu, 0)
                if pure:
                    direct = sum(math.comb(boxes, d) * math.comb(boxes - d, d + mu // 2)
                                 for d in range(boxes + 1))
                else:
                    direct = math.comb(orbitals, (n + mu) // 2) * math.comb(orbitals, (n - mu) // 2)
                require(cg == direct, (model, boxes, n, mu, "fixed weight"))
                yield dict(model=model, boxes=boxes, N=n, two_m=mu, reduced=row.get(mu, 0),
                           cg_weight=cg, direct_weight=direct)


def spectrum(m, g):
    """八自旋的固定磁化矩阵。位为 1 表示向上，逐键加入单态投影。"""
    basis = [s for s in range(256) if s.bit_count() == 4 + m]
    index = {s: i for i, s in enumerate(basis)}
    h = np.zeros((len(basis), len(basis)))
    for i in range(8):
        for j in range(i + 1, 8):
            w = 0.5 * (g + (i // 2 == j // 2))
            for k, s in enumerate(basis):
                if (s >> i ^ s >> j) & 1:
                    h[k, k] += w
                    h[k, index[s ^ (1 << i) ^ (1 << j)]] -= w
    return np.linalg.eigvalsh(h)


def heat():
    for g in (0, 0.125):
        energies = {m: spectrum(m, g) for m in range(-4, 5)}
        for beta in (0, 0.7, 4, 16):
            block = {2: {0: math.exp(-beta), 2: 1.0}}
            root = merge(merge(block))[8]
            reduced = {j // 2: a * math.exp(-beta * g * (20 - j * (j + 2) / 4) / 2)
                       for j, a in root.items()}
            direct = {m: np.exp(-beta * e).sum() for m, e in energies.items()}
            for m in [*energies, "all"]:
                if m == "all":
                    cg = sum((2 * s + 1) * z for s, z in reduced.items())
                    ref = sum(direct.values())
                else:
                    cg = sum(z for s, z in reduced.items() if s >= abs(m))
                    ref = direct[m]
                require(abs(cg - ref) < 2e-11, (g, beta, m, "heat trace"))
                yield dict(g=g, beta=beta, m=m, cg=cg, direct=ref, error=abs(cg - ref))


def matrices():
    r = 0.8
    par = (2 * r / (1 + r**2))**2
    k, e = ellipk(par), ellipe(par)
    plus = (k - e) / (4 * PI)
    minus = k * (1 - (1 - par) * k / e) / (4 * PI)
    a, b = (plus + minus) / 2, (plus - minus) / 2
    yield "D0_r0.8", np.array([[a, b], [b, a]])
    yield "tilted", np.array([[1.8, 0.7], [0.7, 0.6]])


def modes(shape, R):
    """周期盒内 0 < q^T D q/(2T) <= CUTOFF 的全部模，保留正负号。"""
    scale = 2 * PI**2 / R**2
    bound = math.ceil(math.sqrt(CUTOFF / (scale * np.linalg.eigvalsh(shape)[0])))
    x = np.arange(-bound, bound + 1)
    y = x[:, None]
    energy = scale * (shape[0, 0] * x**2 + 2 * shape[0, 1] * x * y + shape[1, 1] * y**2)
    return energy[(energy > 0) & (energy <= CUTOFF)]


def canonical(energy, cap):
    """取不超过 cap 个非零模粒子的配分函数。用循环分解递推，避免枚举占据。"""
    energy = np.sort(energy)
    log_cycle = np.empty(cap + 1)
    log_z = np.zeros(cap + 1)
    for k in range(1, cap + 1):
        end = np.searchsorted(energy, CUTOFF / k, side="right")
        # 额外的 1 来自把粒子数上限补满的单个零模。
        log_cycle[k] = np.log1p(np.exp(-k * energy[:end]).sum())
        terms = log_cycle[1:k + 1] + log_z[k - 1::-1]
        shift = terms.max()
        log_z[k] = shift + np.log(np.exp(terms - shift).sum()) - math.log(k)
    if cap <= 64:
        # 逐模乘几何级数，独立核对每个粒子数上限。
        z = np.ones(cap + 1)
        for w in np.exp(-energy):
            for n in range(1, cap + 1):
                z[n] += w * z[n - 1]
        require(np.max(abs(np.log(z) - log_z)) < 2e-12, "direct occupation product")
    return log_z


def bose():
    periodic, crossover = [], []
    for model, d in matrices():
        scale = math.sqrt(np.linalg.det(d))
        A = 1 / (2 * PI * scale)
        for R in (8, 16, 32, 64, 128, 256):
            energy = modes(d / scale, R)
            area = scale * R**2
            for lam in (0, 0.03, 0.5, 2):
                finite = -np.log(-np.expm1(-energy - lam)).sum() / area
                target = A * spence(-math.expm1(-lam))
                error = abs(finite / target - 1)
                if R == 256:
                    require(error < 9e-4, (model, lam, "pressure"))
                    if lam:
                        corrected = finite - math.log(-math.expm1(-lam)) / area
                        require(abs(corrected / target - 1) < 1e-11, "positive fugacity parameter")
                periodic.append(dict(model=model, D11=d[0, 0], D12=d[0, 1], D22=d[1, 1], R=R,
                                     modes=len(energy), lam=lam, finite=finite, limit=target,
                                     rel_error=error))
            if R > 64:
                continue
            log_z = canonical(energy, R**2)
            for cap in (0, R**2 // 32, R**2 // 4, R**2):
                rho = cap / area
                finite = log_z[cap] / area
                if cap:
                    lam = -math.log(-math.expm1(-rho / A))
                    target = rho * lam + A * spence(-math.expm1(-lam))
                    dual = A * (PI**2 / 6 - spence(-math.expm1(-rho / A)))
                    require(abs(dual - target) < 1e-13, "dilogarithm identity")
                else:
                    lam, target = math.inf, 0.0
                error = abs(finite - target) / A
                if R == 64:
                    require(error < 0.015, (model, cap, "canonical limit"))
                crossover.append(dict(model=model, R=R, cap=cap, rho=rho, lam_star=lam,
                                      finite=finite, limit=target, error_over_A=error))
    return periodic, crossover


def compare(name, rows, write):
    path = HERE / name
    if write:
        with path.open("w", encoding="utf-8", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
    with path.open(encoding="utf-8", newline="") as stream:
        saved = csv.DictReader(stream)
        require(saved.fieldnames == list(rows[0]), f"{name} header")
        for i, (record, row) in enumerate(zip(saved, rows, strict=True), 2):
            require(None not in record and None not in record.values(), f"{name}:{i} column count")
            for key, value in row.items():
                if isinstance(value, (str, int)):
                    ok = record[key] == str(value)
                else:
                    ok = math.isclose(float(record[key]), value, rel_tol=2e-12, abs_tol=2e-11)
                require(ok, f"{name}:{i}:{key}")
    print(f"{name}: {len(rows)} rows verified")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="重新生成并回读四张表")
    args = parser.parse_args()
    start = perf_counter()
    spin, traces = list(counts()), list(heat())
    periodic, crossover = bose()
    compare("counts.csv", spin, args.write)
    compare("heat.csv", traces, args.write)
    compare("periodic.csv", periodic, args.write)
    compare("crossover.csv", crossover, args.write)
    print(f"Max absolute heat-trace error: {max(r['error'] for r in traces):.4g}")
    print(f"Max relative pressure error at R=256: {max(r['rel_error'] for r in periodic if r['R'] == 256):.4g}")
    print(f"Max canonical error / A at R=64: {max(r['error_over_A'] for r in crossover if r['R'] == 64):.4g}")
    print(f"Time: {perf_counter() - start:.2f} s")
