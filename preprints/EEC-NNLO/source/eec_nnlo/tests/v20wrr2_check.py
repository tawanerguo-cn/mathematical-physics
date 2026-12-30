"""Exact and archival checks for the RR m=2 maximal-weight argument."""
if __name__ == "__main__":
    from v20rfseven_guard import install
    install(880)

from collections import Counter
from functools import lru_cache
from hashlib import sha256
from itertools import product
import ast
import gzip
import json

from flint import fmpq_mpoly_ctx, fmpq as Q
from v20wrr2 import RESULTS, arrangement, solve
from v20rpair_faces import catalogue
from v20rpair_det import units0
from v20rpair import F, t, a, d, D, z, B, E, A
from v20rpair_schur import expansion2, reduction, shifted, rational
from v20rpair_dlog import dual


def input_check():
    masks, powers = catalogue()
    old = json.loads((RESULTS / "v20rpair_faces.json").read_text(encoding="utf8"))
    assert {tuple(e): set(c) for e, c, _ in old["rows"]} == masks
    assert powers == {ast.literal_eval(k): v for k, v in old["p0_n0"].items()}
    path = json.loads((RESULTS / "v20wrr2.json").read_text(encoding="utf8"))
    seen = set()
    for item in path["plans"]:
        m = tuple(item["forms"])
        assert all(json.loads(json.dumps(v)) == item[k] for k, v in solve(m).items())
        for e in item["supports"]:
            assert arrangement(e) == m and tuple(e) not in seen
            seen.add(tuple(e))
    assert seen == masks.keys()
    return dict(supports=len(seen), sources=sum(powers.values()),
                p0=sorted({p for p, _ in powers}), n0=sorted({n for _, n in powers}))


def minors():
    # In the determinant, x and s do not count towards the upper edge degree.
    result = {}
    for k, which, f in units0():
        upper = 2 if which else 4
        maxdeg = max(sum(exp[2:]) for exp, _ in f.terms())
        assert maxdeg <= upper
        if k == 1 and not which:
            no_inner = F.from_dict({e: v for e, v in f.terms() if not any(e[2:5])})
            expected = (1+B+E)*((1-t)*a*A + t*d*D + t*(1-t)*z*(a+d)*(A+D))
            assert no_inner == expected
            rem = f - expected
            assert all(any(e[2:5]) for e, _ in rem.terms())
        result[("D" if which else "N") + str(k)] = [len(f), int(maxdeg)]
    return result


def primitives():
    # x = y0+t, r = -R, k = -w.  The D5 primitive is Q(x) / x^(D5-1).
    ctx = fmpq_mpoly_ctx.get(("x", "y", "u", "V"))
    x, y, u, V = ctx.gens()
    n = 0
    for c, k, r, extra in product(range(1, 6), range(1, 6), range(4), range(3)):
        m = c+k+r+extra
        f = (V+y-x)**(c-1)*(x-y)**(k-1)*(x+u)**r
        q = ctx.from_dict({e: b/(e[0]-m+1) for e, b in f.terms()})
        assert x*q.derivative(0)+(1-m)*q == f
        n += 1
    return n


@lru_cache(None)
def leading(k, sev):
    """Untwisted leading part of the projective circuit reduction, at b=0."""
    poles = tuple(i for i, x in enumerate(k) if x < 0)
    D0 = dual(sev, poles)
    L = Counter()

    def add(i, j, w):
        x = list(k)
        x[i] += 1
        x[j] -= 1
        for index, coeff in leading(tuple(x), sev):
            L[index] += coeff*w

    for j, p in enumerate(poles):
        if j >= len(D0) or any(r[p] for r in D0[:j]):
            for i, r in zip(poles[:j], D0[:j]):
                if r[p]:
                    add(i, p, r[p])
            return tuple((i, r) for i, r in L.items() if r)
    if len(poles) < 4+sev:
        return ()
    for j, exp in enumerate(k):
        if exp > 0:
            for i, r in zip(poles, D0):
                if r[j]:
                    add(i, j, r[j])
            return tuple((i, r) for i, r in L.items() if r)
    assert len(poles) == 4+sev and min(k) == -1
    return ((poles, Q(1)),)


def schur_check(e, m, n=3):
    # This route uses the old Schur numerator B2*N-D*C with no degree regrouping.
    # Some separate monomials have nonzero top forms. Their exact sum must vanish.
    w = n-4+sum(v < 8 for v in e)-sum(m[:3])
    sev = int(7 in e)
    count = 0
    total = Counter()
    for mt, sh, w0, x in shifted(w, e, m, False):
        for (i, l, j, u, num), c in expansion2(n, w0).items():
            if not c[0]:
                continue
            for (g, k), v in reduction(n, e, mt, i, l, j, u, num, sh, True).items():
                rate = rational(g)
                if rate.val() != sev-3:
                    continue
                y = list(k)
                y[2] = -4-sev-sum(k)
                for p, z0 in leading(tuple(y), sev):
                    count += 1
                    total[p] += v*x*c[0]*rate.u[0]*z0/rate.v[3-sev]
    assert count > 0 and all(not a for a in total.values())
    return dict(E=e, mu=m, N=n, nonzero_summands=count,
                endpoint_keys=len(total), sum_zero=True)


def archived():
    def lines(t):
        rows = t.splitlines()[1:]
        for line in rows:
            r = line.split()
            assert len(r) == 10 and int(r[5]) == 0
        return len(rows)
    n4 = json.load(gzip.open(RESULTS / "v20rpair_terminal4.json.gz"))["data"]
    out = {}
    for c, item in n4.items():
        t = item["table"]
        assert sha256(t.encode("ascii")).hexdigest() == item["sha256"]
        out["N4_"+c] = lines(t)
    for c in (3, 4, 6):
        jobs = json.load(gzip.open(RESULTS / f"v20rpair_terminal5_{c}.json.gz"))
        out[f"N5_{c}"] = sum(lines(t) for t in jobs["tables"])
    return out


def run():
    checks = [schur_check((5, 6, 13, 14, 29, 30), (0, 0, 0, 0, 1, 1, 1, 0, 1, 0)),
              schur_check((5, 7, 9, 15, 20, 29), (0, 0, 0, 0, 1, 2, 0, 0, 0, 1)),
              schur_check((5, 7, 15, 24, 25, 29), (0, 0, 0, 0, 0, 0, 0, 3, 1, 0))]
    out = dict(minor_nterms_and_max_degrees=minors(), primitive_checks=primitives(),
               Schur=checks, archive_q0_zero=archived(), catalogue=input_check())
    (RESULTS / "v20wrr2_check.json").write_text(
        json.dumps(out, indent=2) + "\n", encoding="utf8")
    print(out)


if __name__ == "__main__":
    run()
