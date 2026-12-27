"""Local extremality by logarithmic derivatives of positive electrical networks.

Compute an exact rank lower bound modulo a prime. No floating point.
Each object represents the leading form at one prescribed integer direction.
Its value and its logarithmic gradient and Hessian are evaluated at units.
A deficient lower bound has no converse. The method is local and does not
enumerate any other ray. See the long-chain note.
"""

import numpy as np
from common import flint_imports

prime = 1000003
assert 2 * prime**3 < 2**63 - 1
assert all(prime % i for i in range(2, 1001))
nmod_mat = flint_imports().nmod_mat


class Lead:
    __slots__ = ("v", "x", "j", "h")

    def __init__(self, v, x, j, h):
        self.v, self.x, self.j, self.h = v, x, j, h

    def __add__(self, other):
        if other is None or other == 0:
            return self
        if self.v < other.v:
            return self
        if self.v > other.v:
            return other
        x = (self.x + other.x) % prime
        if not x:
            raise ArithmeticError("zero leading residue modulo chosen prime")
        a = self.x * pow(x, -1, prime) % prime
        b = (1 - a) % prime
        diff = self.j - other.j
        return Lead(
            self.v,
            x,
            (a * self.j + b * other.j) % prime,
            (a * self.h + b * other.h + (a * b % prime) * np.outer(diff, diff)) % prime,
        )

    __radd__ = __add__

    def __mul__(self, other):
        if other is None or other == 0:
            return 0
        return Lead(
            self.v + other.v,
            self.x * other.x % prime,
            (self.j + other.j) % prime,
            (self.h + other.h) % prime,
        )

    __rmul__ = __mul__

    def __truediv__(self, other):
        return Lead(
            self.v - other.v,
            self.x * pow(other.x, -1, prime) % prime,
            (self.j - other.j) % prime,
            (self.h - other.h) % prime,
        )


def network(one, boundary, weights, ports):
    """Return det G and (ports)^T G^{-1} (ports) by positive pivoting.

    boundary is the ground conductance at every vertex, weights hold the
    remaining undirected conductances. Each port is given by its positive
    charge at every vertex. These can be vectors other than unit vectors.
    """
    size = len(ports[0])
    det = one
    adj = [{} for _ in boundary]
    for (i, j), c in weights.items():
        if not c:
            continue
        assert i != j
        adj[i][j] = adj[j][i] = adj[i].get(j, 0) + c
    alive = set(range(len(boundary)))
    out = [[0] * size for _ in range(size)]
    while alive:
        v = min(alive, key=lambda i: (len(adj[i]), i))
        alive.remove(v)
        neighbors = sorted(adj[v])
        p = sum(adj[v].values(), boundary[v])
        assert p
        det = det * p
        pinv = one / p
        active = [i for i, q in enumerate(ports[v]) if q]
        for i in active:
            scale = ports[v][i] * pinv
            for j in active:
                if i <= j:
                    out[i][j] = out[j][i] = out[i][j] + scale * ports[v][j]
        for a, i in enumerate(neighbors):
            s = adj[v][i] * pinv
            boundary[i] += s * boundary[v]
            for col in active:
                ports[i][col] += s * ports[v][col]
            for j in neighbors[a + 1 :]:
                adj[i][j] = adj[j][i] = adj[i].get(j, 0) + s * adj[v][j]
            del adj[i][v]
    return det, out


def external(one, sides, n):
    y = [[0] * n for _ in range(n)]
    U = one
    for root, vertices, edges, at in sides:
        active = sorted(set(vertices) - {root})
        if not active:
            continue
        index = {v: i for i, v in enumerate(active)}
        boundary = [0] * len(active)
        weights = {}
        ports = [[0] * n for _ in active]
        for j, u in enumerate(at):
            if u != root:
                ports[index[u]][j] = one
        for i, j, a in edges:
            U = U * a
            if root in (i, j):
                boundary[index[j if i == root else i]] += one / a
            else:
                q = tuple(sorted((index[i], index[j])))
                weights[q] = weights.get(q, 0) + one / a
        det, w = network(one, boundary, weights, ports)
        U = U * det
        for i in range(n):
            for j in range(i + 1, n):
                y[i][j] = y[j][i] = y[i][j] + w[i][j]
    return U, y


def test_direction(sides, c, k, full=False):
    # Each side is (source, vertices, (u,v,alpha_order) edges, ordered cut endpoints).
    # First two cut legs are the detectors. Fix the first spectator to r=1.
    n = len(c) + 2
    assert c[0] == min(c) == 0 and all(len(s[3]) == n for s in sides)
    assert sum(len(edges) - len(v) + 1 for _, v, edges, _ in sides) == k + 2 - n
    values = [1] + list(c[1:]) + [j for s in sides for _, _, j in s[2]]
    dim = len(values)
    zero = np.zeros((dim, dim), dtype=np.int64)
    one = Lead(0, 1, np.zeros(dim, dtype=np.int64), zero)
    iterator = iter(Lead(v, 1, d, zero) for v, d in zip(values, np.eye(dim, dtype=np.int64)))
    x = next(iterator)
    r = [one] + [next(iterator) for _ in c[1:]]
    vec = []
    for root, vertices, edges, at in sides:
        vec.append((root, vertices, [(i, j, next(iterator)) for i, j, _ in edges], at))
    assert next(iterator, None) is None
    U, Y = external(one, vec, n)
    conn = {(i, j): u * r[j] * Y[i + 2][j + 2] for i, u in enumerate(r) for j in range(i + 1, len(r))}
    sources = [[u * Y[0][i + 2], u * Y[1][i + 2]] for i, u in enumerate(r)]
    R = sum(r)
    A = sum((z[0] for z in sources), one)
    B = sum((z[1] for z in sources), one)
    det, M = network(one, list(r), conn, sources)
    D = det
    for v in r:
        D = D / v
    W = D * (Y[0][1] + M[0][1])
    T = D * A * B
    K = T + x * R * W
    slopes = 1 + sum(c) - k * R.v + D.v - 2 * K.v - U.v
    # Each polynomial Hessian kills the proposed direction. A nonzero
    # maximal minor of this stacked matrix is sufficient for extremality.
    allrows = np.vstack([p.h for p in (R, U, D, K)])
    assert not ((allrows @ np.array(values, dtype=np.int64)) % prime).any()
    rank = nmod_mat(allrows.tolist(), prime).rank()
    result = dict(
        dim=dim,
        rank=rank,
        corank=dim - rank,
        slope=slopes,
        mD=D.v,
        mU=U.v,
        mK=K.v,
        tie=bool(W and T.v == (x * R * W).v),
    )
    if full:
        return result, allrows, values
    return result
