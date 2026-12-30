"""Section 137. Test tensor reduction, complex shells and complete hard trees."""
import argparse
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import comb, factorial, prod
from pathlib import Path
import mpmath as mp
from common import RESULTS, read_result, save_result

NAME = "m11_one_ward.json"


def poch(z, n):
    return prod(z+k for k in range(n))


def bubble():
    checks = 0
    for b, (s, t), n in product((F(1, 6), F(3, 7), F(-1, 11)),
                                 ((F(0), F(1)), (F(1), F(1)), (F(-2), F(7)),
                                  (F(3, 5), F(2, 3))), range(16)):
        direct, cut = F(0), F(0)
        for m in range(1+n//2):
            c = F(comb(n, 2*m)*factorial(2*m), 4**m*factorial(m))
            ratio = poch(b, n-m)*poch(b, m)/poch(2*b, n)
            direct += c*s**(n-2*m)*(-t)**m/poch(b, m)*ratio
            cut += c*(s/2)**(n-2*m)*((s*s-t)/4)**m/poch(F(1, 2)+b, m)
        assert direct == cut
        checks += 1
    return checks


def sub(v, w):
    return tuple(x-y for x, y in zip(v, w, strict=True))


def add(v, w):
    return tuple(x+y for x, y in zip(v, w, strict=True))


def mul(x, v):
    return tuple(x*y for y in v)


def norm(v):
    return sum(x*x for x in v)


def inversion():
    tests = 0
    for dim, i, t in product((2, 3, 4), range(7), range(4)):
        e = (F(1),) + (F(0),)*(dim-1)
        w = tuple(F(j+2, j+6) for j in range(dim))
        v = tuple(F(j-3, j+4) for j in range(dim))
        u = mul(1/norm(sub(v, w)), sub(v, w))
        a = mul(-1/norm(w), w)
        c = mul(1/norm(sub(e, w)), sub(e, w))
        assert norm(sub(a, c)) == 1/(norm(w)*norm(sub(e, w)))
        assert norm(v)*norm(u) == norm(w)*norm(sub(u, a))
        assert norm(sub(v, e))*norm(u) == norm(sub(e, w))*norm(sub(u, c))
        assert mul(norm(u), v) == add(mul(norm(u), w), u)
        assert norm(v)*norm(u) == norm(w)*norm(u)+2*sum(x*y for x, y in zip(w, u))+1
        lhs = (norm(u)**(-dim)*norm(sub(v, e))**(t-1)
               / (norm(v)*norm(sub(v, w))**(dim-2+i+t)))
        rhs = ((norm(sub(e, w))*norm(sub(u, c)))**(t-1)*norm(u)**i
               / (norm(w)*norm(sub(u, a))))
        assert lhs == rhs
        tests += 1
    return tests


def shells():
    def ray(f, z, zb):
        return f, f*z*zb, f*z, f*zb

    def sq(p):
        return p[0]*p[1]-p[2]*p[3]

    n = 0
    for w, wb, v, f, x, j in product((F(1, 3), F(3, 2), F(-3)),
                                     (F(-2), F(5, 2)), (0, 1), (F(-3, 7), F(4, 9)),
                                     (F(2), F(9)), (F(1), F(5))):
        vb = 1-v
        g = f*(w-1)*(wb-1)/((v-w)*(vb-wb))
        h, J, k, p = ray(x, 0, 0), ray(j, w, wb), ray(g, v, vb), ray(f, 1, 1)
        ell = sub(p, k)
        hp, jp = add(h, k), add(J, ell)
        assert all(not sq(a) for a in (h, J, k, p, ell, hp, jp))
        assert add(hp, jp) == add(add(h, J), p)
        n += 1
    return n


def frequency():
    mp.mp.dps = 55
    n = 0
    for rho, i, b in product((-1, 1), range(15), (mp.mpf("0.12"), mp.mpf("-0.018"))):
        A, B, f = mp.mpf("2.4"), mp.mpf("1.7"), mp.mpf("0.97")
        z = 2*b+i
        direct = -mp.beta(z, 1-z)*(f*A)**(z-1)/B**z
        if rho == 1:
            direct *= mp.exp(-mp.j*mp.pi*(z-1))
        common = rho*mp.pi/mp.sin(2*mp.pi*b)*(f*A)**(2*b-1)/B**(2*b)
        common *= mp.exp(-mp.j*mp.pi*b*(1+rho))
        assert abs(direct/(common*(rho*f*A/B)**i)-1) < mp.mpf("1e-48")
        n += 1
    return n


@lru_cache(None)
def trees(mask):
    """Rooted binary trees as nontrivial clusters including the root."""
    if mask.bit_count() == 1:
        return ((),)
    out = []
    a = (mask-1) & mask
    while a:
        b = mask ^ a
        if a < b:
            for left, right in product(trees(a), trees(b)):
                out.append(tuple(sorted((*left, *right, mask))))
        a = (a-1) & mask
    assert len(out) == len(set(out))
    return tuple(out)


def hard():
    # Generate full trees with N and p first, independently of the cut templates.
    h, j, A, B, N, p = (1 << i for i in range(6))
    H = h | j | A | B
    dist, missing = Counter(), Counter()
    bare = {}
    for side_n, side_p in product(range(2), repeat=2):
        masks = tuple(H | (N if s == side_n else 0) | (p if s == side_p else 0)
                      for s in range(2))
        for pair in product(*(trees(mask) for mask in masks)):
            shifted = any((q & ~p) == (h|j|N) for q in pair[side_n])
            source = pair[side_p]
            sibling = min((q for q in source if q & p), key=int.bit_count) ^ p
            tag = {h: "h", j: "j", A: "D", B: "D", N: "W_N"}.get(sibling, "X")
            missing[f"shifted={int(shifted)},jp={int(tag == 'j')}"] += 1
            if not shifted:
                continue
            dist[tag] += 1
            smaller = tuple(tuple(sorted({q & ~p for q in t if (q & ~p).bit_count() >= 2}))
                            for t in pair)
            slots = bare.setdefault((side_n, smaller), set())
            assert (side_p, sibling) not in slots
            slots.add((side_p, sibling))
    assert len(bare) == 270 and all(len(s) == 16 for s in bare.values())
    assert dist == Counter({"h": 540, "j": 540, "D": 1080, "W_N": 270, "X": 1890})
    assert sum(missing.values()) == 2*(945*15+105**2)
    return {"bare": len(bare), "accepted": sum(dist.values()), "by_slot": dict(dist),
            "full_pairs": dict(missing)}


def evaluate():
    return {"hard": hard(), "shells": shells(), "moments": bubble(),
            "inversions": inversion(), "frequency": frequency(), "tolerance": "1e-48"}


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    data = evaluate()
    if args.check:
        assert data == read_result(NAME)
    if args.out:
        save_result(NAME, data, args.out)
    print(data)
