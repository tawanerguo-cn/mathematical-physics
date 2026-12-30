"""Check the particle-hole map and planar Coulomb normalization. Python 3.10+, NumPy."""

import argparse
import sys
from functools import lru_cache
from itertools import combinations, product
from math import comb, factorial, pi, sqrt
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from check import archive, check, coulomb, pair_sign, scattering
import numpy as np


@lru_cache(None)
def central(n):
    return comb(2*n, n) / 4**n


def pair_block(n, m=None):
    """Total degree n. Start at relative degree r and lower the total spin."""
    basis = np.zeros((n+1, n+1))
    energies = []
    for r in range(n+1):
        if m is None:
            v = np.array([(-1)**i * sqrt(comb(r, i)) for i in range(r+1)])
            energies.append(sqrt(pi)*central(r)/2)
        else:
            v = np.array([(-1)**i * comb(r, i) / sqrt(comb(m, i)*comb(m, r-i))
                          for i in range(r+1)])
            energies.append(central(r)*central(2*m-r+1)/(sqrt(2*m)*central(m+1)**2))
        for s in range(r+1, n+1):
            j = np.arange(1, s+1)
            step = np.sqrt(j if m is None else j*(m+1-j))
            v = np.r_[0., step*v] + np.r_[step[::-1]*v, 0.]
        basis[:, r] = v / np.linalg.norm(v)
    check(np.max(abs(basis.T @ basis - np.eye(n+1))) < 1e-12, ("basis", n, m))
    return (basis * energies) @ basis.T


def occupied(M, n):
    return list(combinations(range(M), n))


def one_body(M, states):
    """All matrices D[i,k] of creation at i after annihilation at k."""
    index = {s: j for j, s in enumerate(states)}
    d = np.zeros((M, M, len(states), len(states)))
    for col, s in enumerate(states):
        for pos, k in enumerate(s):
            rest = s[:pos] + s[pos+1:]
            for i in range(M):
                if i not in rest:
                    target = tuple(sorted(rest+(i,)))
                    d[i, k, index[target], col] = (-1)**(pos + target.index(i))
    return d


def like_charges(v, d):
    pair = np.einsum("ijkl,ikpr,jlrq->pq", v, d, d, optimize=True)
    return (pair - np.einsum("ijjl,ilpq->pq", v, d))/2


def original(M, terms, electrons, holes):
    """Original electron Hamiltonian in determinant order, down before up."""
    masks, phases = [], []
    for a, b in product(electrons, holes):
        occ = a + tuple(M+j for j in range(M) if j not in b)
        masks.append(sum(1 << i for i in occ))
        phases.append((-1)**sum(b))
    index = {mask: j for j, mask in enumerate(masks)}
    h = np.zeros((len(masks),)*2, complex)
    for col, mask in enumerate(masks):
        for r, s in combinations([i for i in range(2*M) if mask >> i & 1], 2):
            rest = mask ^ (1 << r) ^ (1 << s)
            for p, q, u in terms[r, s]:
                pair = (1 << p) | (1 << q)
                if not rest & pair:
                    row = index[rest | pair]
                    h[row, col] += u * pair_sign(rest, r, s) * pair_sign(rest, p, q)
    return h * np.outer(phases, phases)


def sphere(m):
    M = m+1
    v = coulomb(m)
    block_error = 0.
    for n in range(m+1):
        i = np.arange(n+1)
        actual = v[i[:, None], n-i[:, None], i, n-i]
        block_error = max(block_error, float(np.max(abs(actual - pair_block(n, m)))))

    # Keep complex entries so that conjugating holes can affect the comparison.
    u = np.exp(.37j * np.arange(M)**2)
    v = np.einsum("ijkl,i,j,k,l->ijkl", v, u.conj(), u.conj(), u, u)
    terms = scattering(v)
    states = [occupied(M, a) for a in range(M+1)]
    d = [one_body(M, s) for s in states]
    same = [like_charges(v, x) for x in d]
    C = 1/(sqrt(2*m)*central(M))
    D = sqrt(2/m)*M
    entries = 0
    diag, off, imag = 0., 0., 0.
    for a, b in product(range(M+1), repeat=2):
        x, y = len(states[a]), len(states[b])
        h = original(M, terms, states[a], states[b])
        shift = M*(D-C)/2 + (a-b)*(D-C/2)
        target = np.kron(same[a], np.eye(y)) + np.kron(np.eye(x), same[b].conj())
        cross = np.einsum("ilkj,ikpr,jlqs->pqrs", v, d[a], d[b], optimize=True)
        target -= cross.reshape(x*y, x*y)
        diff = h - shift*np.eye(x*y) - (target + (a+b)*C/2*np.eye(x*y))
        diag = max(diag, float(np.max(abs(diff.diagonal()))))
        np.fill_diagonal(diff, 0)
        off = max(off, float(np.max(abs(diff))))
        imag = max(imag, float(np.max(abs(h.imag))))
        entries += h.size
    check(max(diag, off, block_error) < 1e-11 and (m == 1 or imag > .01), ("sphere", m))
    check(entries == comb(2*M, M)**2, ("entries", m))
    return dict(m=m, sectors=(M+1)**2, entries=entries, C_m=C, max_imag=imag,
                diag_error=diag, offdiag_error=off, pair_block_error=block_error)


def form_factors(L):
    """Normalized associated Laguerre polynomials at x=p^2/2, without phases."""
    p, w = np.polynomial.hermite.hermgauss(2*L)
    x = p[L:]**2/2
    f = np.empty((L, L, L))
    for d in range(L):
        prev, curr = 0., x**(d/2)/sqrt(factorial(d))
        for n in range(L-d):
            f[n, n+d] = f[n+d, n] = curr
            prev, curr = curr, ((2*n+1+d-x)*curr - sqrt(n*(n+d))*prev)/sqrt((n+1)*(n+1+d))
    return f, w[L:]


def limits(f, w):
    for n, i, k in ((0, 0, 0), (1, 0, 0), (1, 0, 1), (2, 0, 1),
                    (2, 0, 2), (3, 1, 2), (4, 1, 1), (4, 0, 3)):
        j, l = n-i, n-k
        plane = pair_block(n)[i, k]
        fourier = w @ (f[i, k]*f[j, l])
        check(abs(plane-fourier) < 1e-12, ("plane", n, i, k))
        for m in (4, 16, 64, 256, 1024, 4096):
            value = pair_block(n, m)[i, k]
            yield dict(i=i, j=j, k=k, l=l, m=m, sphere=value, plane=plane,
                       fourier=fourier, difference=value-plane, C_m=1/(sqrt(2*m)*central(m+1)))


def neutral(f, w):
    L = len(f)
    exchange = (f*f) @ w
    C = sqrt(pi/2)
    for t in (0., .5, .75, .875, .9375):
        c = t**np.arange(L)
        truncated = -(c @ exchange @ c)/(c @ c)
        full = -sqrt(pi*(1+t))/2
        check(-C <= truncated <= 0. and abs(truncated-full) <= C*t**L + 1e-12, ("pair", t))
        yield dict(t=t, cutoff=L, truncated=truncated, full=full, tail_bound=C*t**L,
                   potential_bottom=-C, above_bottom=full+C)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="regenerate the three tables")
    write = parser.parse_args().write
    f, w = form_factors(96)
    tables = {"sphere": [sphere(m) for m in range(1, 5)],
              "limits": list(limits(f, w)), "neutral": list(neutral(f, w))}
    for name, rows in tables.items():
        archive("plane/" + name + ".csv", rows, write)
