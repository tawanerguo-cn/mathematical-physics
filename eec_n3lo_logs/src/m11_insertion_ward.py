"""Section 143: reconstruct the insertion slots directly on the oriented templates."""
import argparse
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
from pathlib import Path

import mpmath as mp

import m11_routes as routes
from common import RESULTS, digest, read_result, save_result
from m11_one_ward import trees

NAME = "m11_insertion_ward.json"


def selected(info):
    kind, sigma, _, _, _, s, order, _, insert, _, _, _ = info
    if kind not in ("C1hj", "C1jj", "C1X", "C1RR"):
        return
    g = [a for a, v in insert if v == 13]
    if not g or g[0] < 4:
        return
    pos = s-10
    if kind == "C1jj" and order[pos] != s:
        return
    if kind == "C1RR":
        slot = next(a for a, v in insert if v == s)
        if slot < 4:
            if slot % 2 != pos:
                return
            kind = "D+" if not pos else "D-"
        elif slot == 4 and (g[0] != 4 or insert[-1][1] == s):
            # Both arrows occur in the two-source formula. Its one main
            # term is placed on the side of U_N after the energy integral.
            kind = "WN"
            pos = sigma
        else:
            return
    return kind, pos, g[0]


def reconstruct(key, sigma, s, pos):
    roots, edges = routes.decode(key)
    pair = []
    for side in (0, 1):
        nodes = {side, 2+2*side, 3+2*side}
        if side == sigma:
            nodes.add(6)
        if side == pos:
            nodes.add(s)
        cl = []
        hits = Counter()
        seen = set()

        def visit(node, parent):
            assert node not in seen
            seen.add(node)
            children = []
            for a, b, hard, d in edges:
                if node not in (a, b):
                    continue
                other = b if node == a else a
                if other == parent:
                    continue
                if other in nodes:
                    children.append(visit(other, node))
                else:
                    if d == -1:
                        leaf = 1 if hard else 32
                    elif hard:
                        assert (other, hard) in ((12, 2), (7, 4), (8, 8))
                        leaf = hard
                    else:
                        assert d == 2 and other in (9, 13)
                        leaf = 16
                    children.append(leaf)
                    hits[leaf] += 1
            assert len(children) == 2 and not (children[0] & children[1])
            cl.append(sum(children))
            return cl[-1]

        assert visit(roots[side], None) == 15 + 16*(sigma == side) + 32*(pos == side)
        assert nodes == seen and set(hits.values()) == {1}
        pair.append(tuple(sorted(cl)))
    return tuple(pair)


def compare():
    found = defaultdict(set)
    count = Counter()
    local = defaultdict(Counter)
    n_raw = 0
    for key, info in routes.templates():
        row = selected(info)
        if row is None:
            continue
        kind, pos, g = row
        sigma, s = info[1], info[5]
        pair = reconstruct(key, sigma, s, pos)
        n_raw += 1
        index = (sigma, pos, *pair)
        assert s not in found[index, g]
        found[index, g].add(s)
        if kind == "WN" and len(found[index, g]) == 1:
            continue
        count[kind] += 1
        local[info[1:5], g][kind] += 1
    assert all(row == Counter({"C1hj": 2, "C1jj": 2, "C1X": 7, "D+": 2,
                               "D-": 2, "WN": 1}) for row in local.values())
    assert len(local) == 270*3
    expected = {}
    for sigma, pos in product(range(2), repeat=2):
        masks = tuple(15 + 16*(sigma == side) + 32*(pos == side) for side in (0, 1))
        for pair in product(*(trees(mask) for mask in masks)):
            if not any((q & ~32) == 19 for q in pair[sigma]):
                continue
            sibling = min((q for q in pair[pos] if q & 32), key=int.bit_count) ^ 32
            for g in (4, 5, 6):
                expected[(sigma, pos, *pair), g] = {10, 11} if sibling == 16 else {10+pos}
    assert found == expected and len(found) == 12960
    return {"channels": dict(count), "grouped": len(found), "before_WN_sum": n_raw,
            "digest": digest([(k, sorted(v)) for k, v in sorted(found.items())])}


def phases():
    mp.mp.dps = 65
    b = mp.mpf("1e-21")
    n = 0
    common = -mp.expm1(2*mp.j*mp.pi*b)/(-2*mp.j*mp.pi/b)

    def angular(z):
        return (mp.gamma(1+z)*mp.gamma(b)*mp.gamma(1+b+z)
                * mp.gamma(-b-z)/mp.gamma(1+2*b+z))

    for i in range(10):
        for tau in (-1, 1):
            # Relative to 1/(2 P.p) on the left and 1/(-2 P.p) on the right.
            val = tau**i*(-tau)*(-tau)**i*angular(i)*common
            assert abs(val-tau) < mp.mpf("1e-17")
            n += 1
        # X: one further power in the Beta moment; F=-U.
        assert abs(angular(i+1)*common-(-1)**i) < mp.mpf("1e-17")
        n += 1
        # D: sign of 1/F is reversed under the same replacement.
        raw = mp.gamma(1+i)*mp.gamma(-b-i)*mp.beta(b, 1+b+i)*common
        assert abs(-raw-(-1)**i) < mp.mpf("1e-17")
        assert abs(raw+(-1)**i) < mp.mpf("1e-17")
        n += 2
        # W_N: the half-line and the Feynman fraction residues.
        raw = (-mp.exp(mp.j*mp.pi*b)*mp.beta(1+i, -b-i)
               *mp.gamma(1-b)*common/b)
        assert abs(raw-(-1)**i) < mp.mpf("1e-17")
        n += 1
    return n


def add(*vs):
    return tuple(map(sum, zip(*vs, strict=True)))


def scale(a, v):
    return tuple(a*x for x in v)


def dot(a, b):
    return a[0]*b[0]-sum(x*y for x, y in zip(a[1:], b[1:], strict=True))


def light(E, x, y):
    return scale(E, (1+x*x+y*y, 2*x, 2*y, 1-x*x-y*y))


def kin():
    n = m = 0
    unit = [tuple(F(i == j) for i in range(4)) for j in range(4)]
    for i, j, k in product(range(1, 5), range(1, 4), range(1, 5)):
        A, B = light(F(i, 2), F(2, 3), F(-1)), light(F(j, 4), F(-1), F(2, 5))
        n0, J = light(F(1, 2), F(k, 7), F(0)), light(F(3, 7), F(1), F(-2))
        va, vb, r = F(i, 7), F(k, 5), F(j, 11)
        V = add(scale(va, A), scale(vb, B))
        U = dot(V, V)/(2*dot(n0, V))
        p = scale(U, n0)
        N = add(V, scale(-1, p))
        Ap, Bp = scale(1-r*va, A), scale(1-r*vb, B)
        assert dot(V, V) == 2*U*dot(n0, V) > 0
        assert add(Ap, Bp, scale(r, N), scale(r, p)) == add(A, B)
        assert add(Ap, Bp, scale(r, N)) == add(A, B, scale(-r, p))
        for arm, sign in ((Ap, 1), (Bp, 1), (A, -1), (B, -1)):
            line = add(arm, scale(sign*r, p))
            assert dot(line, line) == sign*2*r*dot(arm, p)
            n += 1
        for v in (N, p, J, A, B, Ap, Bp):
            assert dot(v, v) == 0
            for z in unit:
                # Zero-momentum insertions on both legs of a free BRST doublet.
                def M(x):
                    return add(scale(2*dot(v, z), x), scale(-dot(v, x), z),
                               scale(-dot(z, x), v))
                assert M(v) == scale(dot(v, z), v)
                for x in unit:
                    assert dot(v, M(x)) == dot(v, z)*dot(v, x)
                m += 1
    return {"hard_denominators": n, "adjoint_operator": m}


def run():
    return {"oriented": compare(), "kinematics": kin(), "coefficients": phases(),
            "b": "1e-21", "relative_tolerance": "1e-17"}


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    data = run()
    if args.check:
        assert data == read_result(NAME)
    if args.out:
        save_result(NAME, data, args.out)
    print(data)
