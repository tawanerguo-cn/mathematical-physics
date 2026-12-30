"""Dilute axial Slater cores and the transverse Fierz identity. Python 3.10+, NumPy."""

import argparse
import sys
from collections import Counter, defaultdict
from itertools import combinations
from math import comb, log, sqrt
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from check import ATOL, archive, check, coulomb  # sets the BLAS thread count
import numpy as np
from numpy.polynomial.legendre import leggauss


ERRORS = Counter()


def compare(name, a, b):
    error = float(np.max(np.abs(a - b)))
    check(error < ATOL, (name, error))
    ERRORS[name] = max(ERRORS[name], error)


def dirichlet(m, k, a, b):
    """Act on the four spin blocks of Pi by J_z and J_- separately."""
    length = len(a)
    j = np.arange(1, m + 1)
    ladder = np.r_[0., np.sqrt((m+1-j)*j), 0.]
    total = 0.
    for i, u in ((0, a), (k, -b)):
        for j, v in ((0, a), (k, -b)):
            # The band has entries u_r v_r at (i+r,j+r).
            band = u * v
            z = (j - i) * band
            lower = np.zeros(length + 1)
            lower[1:] += ladder[i+1:i+length+1] * band
            lower[:-1] -= ladder[j:j+length] * band
            total += z @ z + lower @ lower
    return total


def direct(m, h):
    """Legendre moments of the axial density, including its constant term."""
    M = m + 1
    x = m - 2 * np.arange(M, dtype=float)
    prev, curr = np.zeros(M), np.ones(M)
    energy = h.sum()**2
    form = 1.
    size = M * (h @ h)
    for ell in range(1, M):
        form *= (M - ell) / (M + ell)
        if size * form / (2*ell + 1) < 1e-14:
            break
        prev, curr = curr, (((2*ell-1)*x)*curr - (ell-1)*(M-ell+1)*prev) / (ell*(M+ell))
        energy += (h @ curr)**2
    result = energy / sqrt(2*m)
    if m <= 6:
        v = coulomb(m)
        compare("direct contraction", result, np.einsum("abab,a,b->", v, h, h)/2)
    return result


def peak_sample(m, h):
    """Sample the Bernstein polynomial at the largest coefficient's latitude."""
    index = int(h.argmax())
    if index == 0 or index == m:
        return h[index]
    j = np.arange(1, m + 1)
    log_weight = np.r_[0., np.cumsum(np.log((m+1-j)/j) + log(index/(m-index)))]
    weight = np.exp(log_weight - log_weight[index])
    return (weight @ h) / weight.sum()


def core(m, k, A):
    M = m + 1
    l = np.arange(M-k)
    ratio = np.ones(M-k)
    for r in range(k):
        ratio *= (A/m) * (m-l-r) / (l+r+1)
    t = ratio / (1+ratio)
    a, b = np.sqrt(t), np.sqrt(1/(1+ratio))
    compare("orbitals", a*a+b*b, 1.)
    D = dirichlet(m, k, a, b)
    delta = np.diff(np.r_[1., t, 0.])
    compare("Dirichlet identity", k*M-D, k*k*(delta @ delta))
    h = 1 - np.r_[a*a, np.zeros(k)] - np.r_[np.zeros(k), b*b]
    ext = np.r_[np.ones(k), t, np.zeros(k)]
    compare("hole diagonal", h, ext[:M]-ext[k:])
    compare("mass", h.sum(), k)
    check(h.min() >= -ATOL, ("negative charge", m, k, A))
    low, high = peak_sample(m, h), h.max()
    check(low <= high+ATOL, "peak bracket")
    energy = direct(m, h)
    return dict(m=m, k=k, A=A, D=D, kM_minus_D=k*M-D, flips=t.sum(),
                flips_over_A=t.sum()/A, A_peak_sample=A*low, A_peak_upper=A*high,
                direct_g=energy, scaled_direct=sqrt(A)*energy)


def cores():
    for k in range(1, 5):
        for m, A in ((k, .75), (6, 9.), (32, 4.)):
            yield core(m, k, A)
    for k in (1, 2):
        for A in (8, 16, 32, 64, 128):
            yield core(A*A, k, A)
        for m in (1024, 4096, 16384):
            yield core(m, k, 16)


def random_state(m, K):
    """Normalized complex coefficients in the N=m, N_down=K occupation basis."""
    M = m + 1
    masks = [sum(1 << i for i in up+down)
             for up in combinations(range(M), m-K)
             for down in combinations(range(M, 2*M), K)]
    rng = np.random.default_rng(20261229 + 10*m + K)
    v = rng.normal(size=len(masks)) + 1j*rng.normal(size=len(masks))
    return dict(zip(masks, v/np.linalg.norm(v)))


def frame(psi, M, pair):
    """Rows are ordered products of two fermion operators. Capitals create."""
    vectors = defaultdict(lambda: np.zeros((M, M), complex))
    if pair in ("Uu", "Dd"):
        for state in psi:
            vectors[state] = np.zeros((M, M), complex)

    def actions(mask, op):
        offset = 0 if op.lower() == "u" else M
        for i in range(M):
            bit = 1 << (offset+i)
            if bool(mask & bit) != op.isupper():
                yield i, mask ^ bit, (-1)**((mask & (bit-1)).bit_count())

    for state, amplitude in psi.items():
        for j, middle, sign in actions(state, pair[1]):
            for i, target, factor in actions(middle, pair[0]):
                vectors[target][i, j] += amplitude * sign * factor
    if not vectors:
        return np.zeros((M*M, 1), complex)
    return np.stack(list(vectors.values()), axis=-1).reshape(M*M, -1)


def rotations(m, y):
    """Rotate the two spinors together. Integrate the Euler angles of SO(3)."""
    n = 2*m+1
    t, w = leggauss(m+1)
    phase = np.exp(2j*np.pi*np.arange(n)/n)
    t, alpha, gamma = np.meshgrid(t, phase, phase, indexing="ij")
    c, s = np.sqrt((1+t)/2), np.sqrt((1-t)/2)
    p, q = sqrt(1-y), gamma*sqrt(y)

    def coherent(a, b):
        j = np.arange(m+1)
        return (np.sqrt([comb(m, i) for i in j]) *
                a.reshape(-1, 1)**(m-j) * b.reshape(-1, 1)**j)

    x = coherent(c, alpha*s)
    # An independent phase exposes conjugation mistakes in the local identities.
    z = np.exp(.37j) * coherent(c*p-s*q, alpha*(s*p+c*q))
    return x, z, np.repeat(w/(2*n*n), n*n)


def fierz(m, K):
    M = m+1
    psi = random_state(m, K)
    vec = np.array(list(psi.values()))
    ops = {op: frame(psi, M, op) for op in ("Uu", "Dd", "Ud", "Du", "UU", "dd", "du")}

    def product(a, b):
        return (a[:, :, None]*b[:, None, :]).reshape(len(a), M*M)

    def inner(a, b):
        return np.einsum("ri,ri->r", a.conj(), b)

    for y in (0., 1/8, 1/2, 7/8, 1.):
        x, z, weight = rotations(m, y)
        overlap = inner(x, z)
        r = (1-y)**m
        compare("coherent overlap", abs(overlap)**2, r)
        X, Z = product(x, x.conj()), product(z, z.conj())
        E = product(x, z.conj())
        up, down = E @ ops["Uu"], E @ ops["Dd"]
        T = up + down - overlap.conj()[:, None]*vec
        F = weight @ inner(T, T)
        hx, hz = vec-X @ ops["Uu"], vec-Z @ ops["Uu"]
        dx, dz = X @ ops["Dd"], Z @ ops["Dd"]
        plus_x, plus_z = X @ ops["Ud"], Z @ ops["Ud"]
        minus_x, minus_z = X @ ops["Du"], Z @ ops["Du"]
        pm, mp = inner(minus_x, minus_z), inner(plus_x, plus_z)
        compare("local commutator", pm-mp.conj(),
                overlap*(up @ vec.conj()) - (overlap*(down @ vec.conj())).conj())
        B = weight @ mp
        comm = weight @ (pm-mp.conj())
        compare("twirled commutator", comm, (m-2*K)*r/M)
        DD = weight @ inner(dx-hx, dz-hz)
        C = weight @ (inner(vec-hx-dx, vec-hz-dz) + 2*(pm+mp))
        compare("Pauli Fierz", F, (1-DD-C)/2+r)
        HH, PP = weight @ inner(hx, hz), weight @ inner(dx, dz)
        holes = product(z, x) @ ops["UU"]
        electrons = product(z.conj(), x.conj()) @ ops["dd"]
        H2 = weight @ inner(holes, holes)
        P2 = weight @ inner(electrons, electrons)
        compare("hole contraction", HH-H2, (K+1)*r/M)
        compare("down contraction", PP-P2, K*r/M)
        compare("transverse Fierz", M*(F+2*B+HH+PP), (2*K+1)*(1+r))
        compare("normal ordering", M*(F+2*B+H2+P2), 2*K+1)
        difference = plus_x-plus_z
        grad = weight @ inner(difference, difference)
        double = product(x.conj(), x.conj()) @ ops["du"]
        delta = M * (weight @ inner(double, double))
        compare("single site", M*(weight @ inner(plus_x, plus_x)), K-delta)
        compare("spin difference", F, grad+(1+2*delta)/M-H2-P2)
        values = dict(F=F, delta=delta, DD=DD, spin_dot=C, B=B, commutator=comm, HH=HH, PP=PP,
                      hole_pair=H2, down_pair=P2, spin_difference=grad)
        compare("real averages", np.array(list(values.values())).imag, 0.)
        yield dict(m=m, K=K, y=y, **{key: val.real for key, val in values.items()})


def run(write):
    slater = list(cores())
    pairs = [row for m in (2, 3, 4) for K in range(m+1) for row in fierz(m, K)]
    archive("bulk/cores.csv", slater, write)
    archive("bulk/fierz.csv", pairs, write)
    for name, error in ERRORS.items():
        print(f"{name:24s} {error:.4g}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="regenerate both tables")
    run(parser.parse_args().write)
