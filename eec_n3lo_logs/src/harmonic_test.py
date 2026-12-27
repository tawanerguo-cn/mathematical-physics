"""Exact finite checks of the signed and positive Dirichlet transformations.

Only the length changes, coefficients, weights and phases are tested here.
No Mellin integral, physical limit or cut cancellation is inferred from samples.
"""

import argparse
from itertools import product
from math import prod
from pathlib import Path
from random import Random

from common import RESULTS, digest, flint_imports, save_result

flint = flint_imports()
Q, Mat = flint.fmpq, flint.fmpq_mat
SEED = 19012026

# Each edge has its own index, including the two internal bubble edges.
# Vertices 0,...,t-1 are the boundary. All others are internal.
GRAPHS = {
    "Y": (3, [(0, 3), (1, 3), (2, 3)]),
    "four_leaves": (4, [(0, 4), (1, 4), (2, 5), (3, 5), (4, 5)]),
    "triangle": (3, [(0, 3), (1, 4), (2, 5), (3, 4), (4, 5), (5, 3)]),
    "bubble": (2, [(0, 2), (1, 3), (2, 3), (2, 3)]),
    "degree_four": (4, [(0, 4), (1, 4), (2, 4), (3, 4)]),
    "mixed_degrees": (5, [(0, 5), (1, 5), (2, 5), (5, 6), (3, 6), (4, 6)]),
}


def diag(values):
    a = Mat(len(values), len(values))
    for i, v in enumerate(values):
        a[i, i] = v
    return a


def part(a, rows, cols):
    return Mat(len(rows), len(cols), [a[i, j] for i in rows for j in cols])


def boundary_values(response, eta):
    y = response * Mat(len(eta), 1, eta)
    return list(eta) + [y[i, 0] for i in range(y.nrows())]


class Graph:
    def __init__(self, t, edges):
        self.edges = edges
        self.n = 1 + max(max(e) for e in edges)
        self.T, self.I = range(t), range(t, self.n)
        self.E = range(len(edges))
        self.D = Mat(self.n, len(edges))
        self.degree = [0] * self.n
        for k, (i, j) in enumerate(edges):
            self.D[i, k], self.D[j, k] = 1, -1
            self.degree[i] += 1
            self.degree[j] += 1
        assert all(self.degree[i] == 1 for i in self.T)

    def blocks(self, conductance):
        L = self.D * diag(conductance) * self.D.transpose()
        B = part(L, self.I, self.I)
        # Sylvester's criterion also checks the indefinite-edge construction.
        for n in range(1, len(self.I) + 1):
            assert part(B, range(n), range(n)).det() > 0
        B_it = part(L, self.I, self.T)
        P = -B.inv() * B_it
        C = part(L, self.T, self.T) + B_it.transpose() * P
        return B, P, C

    def components(self, s):
        # Count loops from virtual edges in each actual component, independently
        # of the incidence identity used on the right hand side of the phase.
        left = set(range(self.n))
        loops = []
        while left:
            a = min(left)
            comp = {a}
            for _ in range(self.n):
                for i, j in self.edges:
                    if s[i] == s[j] and (i in comp or j in comp):
                        comp.update((i, j))
            if comp.isdisjoint(self.T):
                return None
            left.difference_update(comp)
            loops.append(
                (
                    s[a],
                    sum(i in comp and j in comp for i, j in self.edges)
                    - len(comp.intersection(self.I)),
                )
            )
        return loops

    def phase(self, s, loops):
        # Compare coefficients in units of pi/2, modulo 4 for the constant
        # only. The independent symbols are H and every individual nu_e.
        virtual = [s[i] if s[i] == s[j] else 0 for i, j in self.edges]
        signed_loops = sum(sign * count for sign, count in loops)
        assert sum(count for _, count in loops) == sum(bool(v) for v in virtual) - len(self.I)
        constant = sum(1 - s[i] for i in self.I) - sum(virtual) + 5 * signed_loops
        assert (constant + len(self.I)) % 4 == 0
        assert 2 * signed_loops == sum(s[i] for i in self.T) + sum(
            s[i] * (self.degree[i] - 2) for i in self.I
        )
        assert [2 * a for a in virtual] == [s[i] + s[j] for i, j in self.edges]

    def jacobian(self, ell, B, u):
        # Differentiate the original harmonic equations with respect to
        # each log(ell_e). Then form the full edge-by-edge log Jacobian,
        # without using its predicted determinant reduction.
        D = part(self.D, self.I, self.E)
        J = Mat(len(self.I), len(self.E), [abs(D[i, j]) for i in range(len(self.I)) for j in self.E])
        flow = [(u[i] - u[j]) / ell[k] for k, (i, j) in enumerate(self.edges)]
        du = B.inv() * D * diag(flow)
        dlog = diag([1 / u[i] for i in self.I]) * du
        assert (diag([1] * len(ell)) - J.transpose() * dlog).det() == 1

    def positive(self, ell, eta):
        B, P, C = self.blocks([1 / a for a in ell])
        return B, boundary_values(P, eta), C

    def check(self, s, values, order, inverse=False):
        # Forward input is one alpha or pivot x per edge. In the reverse
        # test an arbitrary positive ell fixes u and hence the internal signs.
        eta = [Q(a) for a in s[: len(self.T)]]
        if inverse:
            _, u0, _ = self.positive(values, eta)
            if any(not a for a in u0):
                return None  # The image hits a wall of the sign partition.
            s = tuple(1 if a > 0 else -1 for a in u0)
            assert self.components(s) is not None
            vals = [values[k] / abs(u0[i] * u0[j]) for k, (i, j) in enumerate(self.edges)]
        else:
            vals = values
        M = [k for k in order if s[self.edges[k][0]] != s[self.edges[k][1]]]
        V = [k for k in self.E if k not in M]
        B, P, C = self.blocks([1 / a if k in V else 0 for k, a in enumerate(vals)])
        U = prod(vals[k] for k in V) * B.det()
        # Unsigned endpoint sums in (19.1), before orienting any cut.
        A = Mat(self.n, len(M))
        for j, k in enumerate(M):
            a, b = self.edges[k]
            A[a, j] = A[b, j] = 1
        Ai = part(A, self.I, range(len(M)))
        G0 = Ai.transpose() * B.inv() * Ai
        v0 = part(A, self.T, range(len(M))).transpose() + Ai.transpose() * P
        G, v, c = Mat(G0), Mat(v0), -C
        R, x = [], []
        for a, k in enumerate(M):
            z = vals[k] - G[a, a] if inverse else vals[k]
            assert z > 0
            x.append(z)
            R.append(z + G[a, a])
            # Only the unprocessed entries of G and v will be read again.
            b = part(G, range(len(M)), [a])
            w = part(v, [a], self.T)
            c += w.transpose() * w / z
            v += b * w / z
            G += b * b.transpose() / z
        if M:
            cross = diag(R) - G0
            assert cross.det() == prod(x)
            assert c == -C + v0.transpose() * cross.inv() * v0
            for i in range(1, len(M) + 1):
                assert part(cross, range(i), range(i)).det() == prod(x[:i])
        beta = list(vals)
        for k, length in zip(M, R):
            beta[k] = length
        L, P_signed, C_signed = self.blocks(
            [s[i] * s[j] / beta[k] for k, (i, j) in enumerate(self.edges)]
        )
        assert L.det() * prod(beta) == U * prod(x)
        assert c == -diag(eta) * C_signed * diag(eta)
        q = boundary_values(P_signed, eta)
        assert all(s[i] * q[i] >= 1 for i in self.I)
        ell = [beta[k] / abs(q[i] * q[j]) for k, (i, j) in enumerate(self.edges)]
        Bp, u, Cp = self.positive(ell, eta)
        assert all(a * b == 1 for a, b in zip(q, u))
        if inverse:
            assert ell == values and u == u0
        for i in self.T:
            for j in range(i):
                assert c[i, j] == -Cp[i, j] > 0
        self.jacobian(ell, Bp, u)
        Up = Bp.det() * prod(ell)
        assert U * prod(x) == Up * prod(abs(u[i]) ** (2 - self.degree[i]) for i in self.I)
        # Independent integer exponents test the entire transformed weight,
        # including dlog x -> dlog R (the ordinary triangular Jacobian is 1).
        H = 5
        nu = [1 + k % 3 for k in self.E]
        old = U ** (-H) * prod(vals[k] ** nu[k] for k in V)
        old *= prod(z ** (1 - H) * a ** (nu[k] - 1) for k, z, a in zip(M, x, R))
        new = Up ** (-H) * prod(a**n for a, n in zip(ell, nu))
        for i in self.I:
            sigma = sum(nu[k] for k, e in enumerate(self.edges) if i in e)
            new *= abs(u[i]) ** ((self.degree[i] - 2) * H - sigma)
        assert old * prod(R) / prod(x) == new
        return [list(s), M, list(map(str, x)), list(map(str, ell)), list(map(str, u)), str(Up)]

    def nonunit(self, ell):
        eta = [Q(2 * i + 3, i + 2) for i in self.T]
        B, u, C = self.positive(ell, eta)
        assert min(u) > 0
        self.jacobian(ell, B, u)
        beta = [ell[k] / (u[i] * u[j]) for k, (i, j) in enumerate(self.edges)]
        B0, q, C0 = self.positive(beta, [1 / a for a in eta])
        assert all(a * b == 1 for a, b in zip(q, u))
        for i in self.T:
            for j in range(i):
                assert C[i, j] == C0[i, j] / (eta[i] * eta[j])
        assert B0.det() * prod(beta) == B.det() * prod(ell) * prod(
            u[i] ** (2 - self.degree[i]) for i in self.I
        ) / prod(eta)


def compute():
    rng = Random(SEED)
    tests = {}
    for name, (t, edges) in GRAPHS.items():
        graph = Graph(t, edges)
        checks = []
        counts = {"admissible": 0, "forward": 0, "reverse": 0, "wall_redraws": 0, "nonunit": 0}
        for s in product([1, -1], repeat=graph.n):
            loops = graph.components(s)
            if loops is None:
                continue
            graph.phase(s, loops)
            counts["admissible"] += 1
            for order in (list(graph.E), list(reversed(graph.E))):
                values = [Q(rng.randint(1, 17)) for _ in graph.E]
                checks.append(graph.check(s, values, order))
                counts["forward"] += 1
        for eta in product([1, -1], repeat=t):
            for attempt in range(32):
                ell = [Q(rng.randint(1, 17)) for _ in graph.E]
                order = list(graph.E)
                rng.shuffle(order)
                case = graph.check(eta, ell, order, inverse=True)
                if case is not None:
                    break
                counts["wall_redraws"] += 1
            assert case is not None
            checks.append(case)
            counts["reverse"] += 1
            graph.nonunit(ell)
            counts["nonunit"] += 1
        tests[name] = dict(
            leaves=t,
            edges=[list(e) for e in edges],
            r=len(edges) - len(graph.I),
            **counts,
            trace_sha256=digest(checks),
        )
    return dict(
        seed=SEED,
        integer_lengths=[1, 17],
        tests=tests,
        totals={key: sum(q[key] for q in tests.values()) for key in counts},
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS)
    report = compute()
    save_result("harmonic_test.json", report, parser.parse_args().out)
    print(report["totals"])
