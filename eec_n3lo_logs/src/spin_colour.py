"""Independent algebra checks of the coloured graph in section 28.

Clifford matrices below are *numerical representations in even dimensions*.
The finite-field calculation checks Taylor coefficients exactly at the test
points. Symbolic D dependence is derived by contractions in the text.
"""

import argparse
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np
from common import RESULTS, save_result

P = 65537
I = 256
assert I * I % P == P - 1


def inv(x):
    return pow(int(x) % P, -1, P)


def dm(dim):
    """Mostly minus signature. All products fit int64 after every reduction."""
    sig = [np.array([[0, 1], [1, 0]], dtype=np.int64), np.array([[0, -I], [I, 0]], dtype=np.int64)]
    z = np.diag([1, -1]).astype(np.int64)
    v = []
    for j in range(dim // 2):
        for m in sig:
            v.append(
                np.kron(
                    np.kron(
                        np.diag(
                            z.diagonal() if j == 1 else [(-1) ** i.bit_count() for i in range(2**j)]
                        ),
                        m,
                    ),
                    np.eye(2 ** (dim // 2 - j - 1), dtype=np.int64),
                )
            )
    v = np.stack(v)
    v[1:] *= I
    return v % P


def spin(dim):
    gamma = dm(dim)
    sz = len(gamma[0])
    met = np.array([1] + [-1] * (dim - 1), dtype=np.int64)
    es = np.eye(dim, dtype=np.int64)
    eye = np.eye(sz, dtype=np.int64)
    h = dim // 2 - 1

    def dot(x, y):
        return int((x % P * met) @ (y % P)) % P

    def sl(x):
        return np.einsum("a,aij->ij", x % P * met, gamma) % P

    def mm(*xs):
        res = xs[0] % P
        for x in xs[1:]:
            res = (res @ (x % P)) % P
        return res

    def sand(X):
        return sum(sign * mm(g, X, g) for g, sign in zip(gamma, met)) % P

    for i in range(dim):
        for j in range(dim):
            assert not np.any(
                (gamma[i] @ gamma[j] + gamma[j] @ gamma[i] - 2 * dot(es[i], es[j]) * eye) % P
            )
    n = (es[0] + es[-1]) * inv(2) % P
    nb = (es[0] - es[-1]) * inv(2) % P
    Q = es[0]
    assert dot(n, nb) * 2 % P == 1

    # Quadratic jets of the complete collinear numerator, without using
    # either the eikonal replacement or transversality simplifications.
    def mul(x, y):
        return np.stack([sum(mm(x[i], y[k - i]) for i in range(k + 1)) % P for k in range(3)])

    def mat(x):
        return np.stack([sl(xx) for xx in x])

    def const(x):
        return np.stack([x, x * 0, x * 0])

    def leg(J, v):
        return np.stack([J * n, J * v, (-dot(v, v) * J % P) * nb]) % P

    tests = 0
    for trial in range(2):
        J, K = 2 + trial, 5 - trial
        E = J + K
        v = sum(((r + trial) ** 2 + 3) * es[r] for r in range(1, dim - 1)) % P
        w = sum((r + 3 * trial + 1) * es[r] for r in range(1, dim - 1)) % P
        delta = -J * K * dot(v - w, v - w) % P
        assert delta
        j = leg(J, v)
        k = leg(K, w)
        c = (j + k) % P
        v1 = const(0 * n)
        v2 = const(0 * n)
        m = const(0 * n)
        v1[2] = (trial + 1) * n % P
        v2[2] = (trial + 7) * n % P
        m[2] = np.arange(7, 7 + dim, dtype=np.int64) ** (trial + 1) % P
        left = mat(c + v1 + v2 + m)
        right = mat(c)
        r1 = mat(-k + v2)
        r2 = mat(-k - 2 * v2)
        for eta in es:
            for lam in es:
                mid = mul(
                    mul(mul(mul(mat(j + v1 + m), const(sl(eta))), mat(j + v1)), const(sl(lam))), mat(j)
                )
                m1 = mul(r1, mid)
                m2 = mul(mid, r2)
                sandwich = np.stack([sand(xx) for xx in mid])
                for r in es:
                    dots = [dot(rr, r) for rr in 2 * k + v2]
                    x = (
                        np.stack(
                            [sum(dots[i] * sandwich[l - i] for i in range(l + 1)) for l in range(3)]
                        )
                        % P
                    )
                    y = const(sl(r))
                    core = mul(mul(left, (x + mul(m1, y) + mul(y, m2)) % P), right)
                    pred = (
                        -4
                        * delta
                        * (h * K**2 + E * J)
                        * (2 * J * dot(n, eta))
                        * (2 * J * dot(n, lam))
                        * dot(n, r)
                        % P
                    )
                    assert not np.any(core[:2]), (dim, trial, eta, lam, r, "lower")
                    assert not np.any((core[2] - pred * sl(n)) % P), (
                        dim,
                        trial,
                        eta,
                        lam,
                        r,
                        core[2],
                        pred * sl(n) % P,
                    )
                    tests += 1
    B = inv(4)
    u = 9 * inv(25) % P
    v = (1 - u) % P
    a = (v * B % P * n + u * nb + 6 * inv(25) % P * es[1]) % P
    D = (B * n + nb) % P
    l = (D - a) % P
    assert dot(a, a) == dot(l, l) == 0 and dot(D, D) == B and (2 * dot(n, a) - u) % P == 0
    R = (2 * h * D + (B * B - 2 * h * B) % P * n) % P

    def H(x, y):
        return (dot(x, R) * dot(y, a) + dot(y, R) * dot(x, a) - dot(R, a) * dot(x, y)) % P

    for x in es:
        for y in es:
            # Q=(1,0,...,0), so the physical projector selects spatial mu.
            tr = (
                sum(
                    int(np.trace(mm(sl(n), g, sl(D), sl(x), sl(a), sl(y), sl(D), g))) for g in gamma[1:]
                )
                % P
            )
            assert (tr * inv(sz) - H(x, y)) % P == 0, (dim, x, y, tr * inv(sz) % P, H(x, y))

    def O(k, x):
        return (2 * dot(l, k) * x - dot(k, x) * l - dot(l, x) * k) % P

    def phi(C):
        return sum(int(sign) * H(O(n, e), O(C, e)) for e, sign in zip(es, met)) % P

    def center(x, y):
        return (dot(n, a) * (2 * x + y) + dot(n, y - x) * a - dot(a, x + 2 * y) * n) % P

    for A0, B0, L0 in [(3, 5, 1), (11, 2, 9), (5, 0, 0), (0, 7, 0)]:
        x = (A0 * inv(u) * a + B0 * inv(v) * l + L0 * n) % P
        y = (A0 * inv(v) * l + B0 * inv(u) * a + L0 * n) % P
        C = center(x, y)
        predC = (
            inv(2)
            * ((2 * A0 + B0) * (a - (B * inv(v) % P) * n) + (2 * B0 + A0) * (u * inv(v) % P) * l)
            % P
        )
        assert not np.any((C - predC) % P) and dot(C, l) == 0, (C, predC, dot(C, l))
        val = (3 * u * B**2 * inv(8) * (4 * h * A0 + (2 * h - B) * v * B0)) % P
        assert (phi(C) - val) % P == 0, (dim, u, phi(C), val)
    return dict(D=dim, dimension=sz, jet_matrices=tests, hard_pairs=dim**2, soft_contractions=4)


def colour(word):
    """C_F normalisation Tr(t^a t^b)=delta(a,b)/2, f=-2i Tr([,])."""
    out = Counter()
    for mask in range(16):
        words = [word] + [
            w[1] + w[0] + w[2] if (mask >> i) & 1 else w
            for i, w in enumerate(["hj2", "BD2", "DCy", "Mxy"])
        ]
        pts = defaultdict(list)
        n = 0
        for w in words:
            for j, c in enumerate(w):
                pts[c].append((n + j, n + (j + 1) % len(w)))
            n += len(w)
        assert len(pts) == 10 and all(len(p) == 2 for p in pts.values())
        for k in range(1024):
            lab = list(range(n))

            def root(i):
                while lab[i] != i:
                    i = lab[i]
                return i

            def join(a, b):
                lab[root(a)] = root(b)

            for i, ((a, b), (c, d)) in enumerate(pts.values()):
                if k >> i & 1:
                    join(a, b)
                    join(c, d)
                else:
                    join(a, d)
                    join(c, b)
            power = len({root(i) for i in range(n)}) - k.bit_count()
            out[power] += (-1) ** (mask.bit_count() + k.bit_count())
    # (-2i)^4 / 2^10 = 1/64
    return {str(a): v for a, v in sorted(out.items()) if v}


def direct_colour(n):
    """Independent contractions in explicit SU(2), SU(3) generators."""
    T = []
    for i in range(n):
        for j in range(i):
            m = np.zeros((n, n), dtype=complex)
            m[i, j] = 1
            T.extend([(m + m.T) / 2, (m - m.T) / (2j)])
        if i:
            m = np.diag([1] * i + [-i] + [0] * (n - i - 1))
            T.append(m / np.sqrt(2 * i * (i + 1)))
    t = np.array(T)
    f = -2j * np.einsum("aij,bjk,cki->abc", t, t, t)
    f = f - np.swapaxes(f, 0, 1)
    assert np.max(abs(f.imag)) < 1e-12
    # Arrows: b=FZ, a=PW, x=SV, c=GX, j=QJ, h=e_Q, m=e_S, d=XZ, q=QZ.
    # Independent contraction tree chosen to avoid a large dense intermediate.
    Z = np.einsum("bdq,dcy->bqcy", f, f, optimize=True)
    Y = np.einsum("bqcy,mxy->bqcmx", Z, f, optimize=True)
    X = np.einsum("bqcmx,hjq->bcmxhj", Y, f, optimize=True)
    A = np.einsum("bis,ast,xtu,cuv,jvw,awr->bcxjir", t, t, t, t, t, t, optimize=True)
    P1 = np.einsum("bcxjir,bcmxhj->irhm", A, X, optimize=True)
    val = [np.einsum("irhm,hrv,mvi->", P1, t, t), np.einsum("irhm,mrv,hvi->", P1, t, t)]
    assert abs(val[0]) < 1e-10 and abs(val[1] - n * (n * n - 1) * (n * n - 3) / 64) < 1e-10
    return [round(x.real * 64) for x in val]


def compute():
    c1 = colour("B1xCj1hM")
    c2 = colour("B1xCj1Mh")
    assert not c1 and c2 == {"1": 3, "3": -4, "5": 1}
    return dict(
        P=P,
        spins=[spin(d) for d in (4, 6, 8)],
        trace_times_64=dict(parent=c1, daughter=c2),
        checks_times_64={str(n): direct_colour(n) for n in (2, 3)},
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, default=RESULTS)
    data = compute()
    save_result("spin_colour.json", data, parser.parse_args().out)
    print(data)
