"""Section 120. Recoil-splitting supports, time phases and endpoint slopes."""
import argparse
from collections import Counter
from functools import lru_cache
from itertools import product
from pathlib import Path

from common import RESULTS, read_result, save_result, digest
from single_shapes import delete, parent, unpack

SOURCE = "single_shapes.json.gz"


def table(hist):
    return [[*(list(t) if isinstance(t, tuple) else t for t in k), v]
            for k, v in sorted(hist.items())]


def records(base):
    rec = read_result(SOURCE, base)["by_id"]["113"]
    assert digest(rec["fibres"]) == rec["fibre_digest"]
    hard = rec["hard"]
    assert hard == 229 and rec["soft"] == 24

    @lru_cache(None)
    def describe(tree):
        sibling = parent(tree, 2) ^ 2
        sk = delete(tree, 2)
        pure = tuple(m for m in sk if not m & hard)
        outer = [q for q in pure + (8, 16) if not any(q < m and q & m == q for m in pure)]
        leaves = [parent(sk, q) & hard for q in outer]
        al = tuple(y for y in leaves if y & 192)
        bl = tuple(y for y in leaves if y & 4)
        assert all(y in (64, 128, 192) for y in al)
        assert all(y == 4 for y in bl)
        return sibling, al, bl

    @lru_cache(None)
    def supports(tree):
        # Local forms in D, H=2 A.K_A and a f after daughter factors.
        local, wide = [], []
        for mask in tree:
            q = mask & hard
            if q in (64, 128, 192):
                local.append((int(q == 192), int(bool(mask & 24)), int(bool(mask & 2))))
            elif sum(bool(q & k) for k in (192, 4, 33)) >= 2:
                wide.append(q)
        return tuple(sorted(local)), tuple(sorted(wide))

    classes, local, wide, owners, examples = Counter(), Counter(), Counter(), Counter(), {}
    for fid, cell in enumerate(rec["fibres"]):
        for idx, (left, right, _) in enumerate(unpack(cell, rec["shares"])):
            p, q = describe(left), describe(right)
            if p[0] == 32:
                left, right, p, q = right, left, q, p
            assert q[0] == 32 and p[0] != 32
            assert len(p[1]+q[1]) == len(p[2]+q[2]) == 1
            tag = p[0] & hard
            assert tag in (0, 4, 64, 128, 192)
            name = "W" if not tag else ("DB" if tag == 4 else "DA")
            if name == "DB":
                assert p[2] == (4,) and not q[2]
                order = "Y_then_D" if p[0] & 24 else "D_then_Y"
                assert sum((m & hard) == 4 for m in left) == 2
            else:
                order = "-"
            a, aa = supports(left)
            b, bb = supports(right)
            terms = a + b
            assert any(t[0] and (t[1] or t[2]) for t in terms)
            if name != "DA":
                # f on W inside a soft subtree is included in the Y momentum.
                assert all(not z or y for d, y, z in terms)
                assert sum(d*y for d, y, z in terms) == 1
                assert all(d or y for d, y, z in terms)
            else:
                assert all(sum(t) > 0 for t in terms)
            classes[name, order] += 1
            who = (p[1] + q[1])[0]
            owners[name, "parent" if who == 192 else "daughter"] += 1
            local[name, tuple(sorted("".join(str(x) for x in t) for t in terms))] += 1
            for k in aa + bb:
                wide[name, k] += 1
            examples.setdefault(name+order, [fid, idx, list(left), list(right)])
    assert classes == {("W", "-"): 59130, ("DB", "Y_then_D"): 13770,
                       ("DB", "D_then_Y"): 13770, ("DA", "-"): 62370}
    assert sum(classes.values()) == rec["pairs"] == 149040
    return dict(source=SOURCE, fibre_digest=rec["fibre_digest"], classes=table(classes),
                soft_endpoint=table(owners), local_supports=table(local),
                hard_masks=table(wide), examples=examples)


def endpoint_fan():
    # The only residual coupled sums use J, X, T, y*T.
    rays = []
    for j, x, t, yt in product(range(2), repeat=4):
        if yt < t or j+x+t+yt == 0:
            continue
        y = yt-t
        v = max(j, x)
        special = 2*(j+x)+5*v+4*t+y
        assert special-2*x > 0
        rays.append([j, x, t, y, special, special-2*x, special+2*(v+t)])
    assert len(rays) == 11
    return rays


def phases():
    # All parity classes in the DB ordering calculation.
    rows = []
    for u, j, M_minus_j in product(range(2), repeat=3):
        M = M_minus_j + j
        g = u+j-M
        lhs = (-1)**(1+j+u+M)
        rhs = -(-1)**abs(g)
        assert lhs == rhs and 1+j-2-M < 0
        rows.append([u, j, M_minus_j, lhs])
    return rows


def route_words(base):
    """Compare each restricted side sum with the signed Y cells of section 37."""
    data = read_result("m9_routes.json.gz", base)
    count, seen = Counter(), Counter()

    def valid(kind, n, p, z, a, b):
        # Here a,b have section 117 names. The sign of W is opposite to P.
        w = 1-p
        if z not in (n, a, b):
            return False
        if kind == "RA_D":
            return True
        if kind == "RB_D":
            return w == a
        if kind == "RA_WN":
            return w == z  # After removing the zero of (37.13).
        assert kind in ("RA_WA", "RB_WA")
        return w == z or (w == a and z in (n, b))

    for line in data["records"]:
        if not line.startswith(("RA_", "RB_")):
            continue
        key, _, _, mask, *_ = line.split()
        kind, sigma = key.rsplit("_", 1)
        actual = {r for r in product(range(2), repeat=4)
                  if int(mask, 16) >> (8*r[0]+4*r[1]+2*r[2]+r[3]) & 1}
        pos = (0, 2) if kind == "RA_D" else (2,) if kind.startswith("RA") else (3,)
        fixed = {tuple(r[i] for i in pos) for r in actual}
        for sub in fixed:
            block = {r for r in actual if tuple(r[i] for i in pos) == sub}
            expected = {r for r in product(range(2), repeat=4)
                        if tuple(r[i] for i in pos) == sub and valid(kind, int(sigma), *r)}
            assert block == expected, (key, mask, sub, block, expected)
            assert kind == "RA_D" or {r[0] for r in block} == {0, 1}
            count[kind] += 1
        seen[kind] += 1
    assert count == {"RA_D": 22680, "RB_D": 10260, "RA_WA": 5130,
                     "RA_WN": 5130, "RB_WA": 5130}
    return {k: [seen[k], count[k]] for k in sorted(count)}


def compute(base=RESULTS):
    rec = records(base)
    rec.update(route_groups_and_fixed_blocks=route_words(base),
               ray_columns=["J", "X", "T", "y", "special_s", "special_both", "ordinary"],
               hard_rays=endpoint_fan(), phase_columns=["u", "j", "M-j", "relative_sign"],
               phase_parities=phases())
    return rec


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS, help="input and output directory")
    args = parser.parse_args()
    report = compute(args.out)
    save_result("recoil_real.json", report, args.out)
    print(report["classes"], report["soft_endpoint"], report["hard_rays"])
