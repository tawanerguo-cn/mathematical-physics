"""Verify the delivered records. The default is read-only.

--ranks re-evaluates raw faces, ranks, integrality and order witnesses.
--catalog generates every labelled graph and cross-checks the degree enumeration.
--deep combines those with the independent algebra, flavour table, long-chain
rank computations and the original-graph matching, in a temporary directory.
Regenerate from scratch via regenerate.py to include independent ray discovery.
"""

import argparse, hashlib
from collections import Counter, defaultdict
from pathlib import Path
import tempfile
from common import ROOT, RESULTS, read_result, save_result, digest, freeze
import bubbles, chart_check, chain, cuts, flavour, graphs, lower, orbits, replay, routes, side_join, side_replay
from fan import grp, certify, effective_order
import order5_routes, threebody_check, soft4


def check_bare_highest(base):
    """The leading NS bare skeleton needed one flavour down in counterterms."""
    checked = defaultdict(set)
    for h, left, right in bubbles.cuts(1, 0, False):
        a, b = graphs.shape(left), graphs.shape(right)
        if a is None or b is None:
            continue
        n = len(left[-1])
        k = 1 + h
        e = tuple(sorted(set(a[0] + b[0])))
        loops = tuple(sorted(a[1] + b[1]))
        assert not loops
        checked[k, n].add(graphs.canonicalkey(graphs.simple(n, e, loops)))
    assert set(checked) == {(1, 3), (2, 4)}
    keys3 = graphs.pairshapes(3, checked[1, 3])
    keys4 = graphs.pairshapes(4, checked[2, 4])
    assert len(keys3) == 4 and len(keys4) == 7
    for key in keys3:
        x = certify(key, 3, 1, True)
        assert [r["slope"] for r in x["rays"]] == [1]
    reference = {
        freeze(x["key"]) for x in read_result("non_singlet.json.gz", base) if x["id"][:2] == [2, 4]
    }
    assert len(reference) == 39 and set(keys4) <= reference
    return {"three": len(keys3), "four": len(keys4), "containing_families": len(reference)}


def crosscheck_orders(base):
    """Independent check of the slope formula in the bounded-resistance sector."""
    profile = Counter()
    for n in (4, 5, 6):
        for entry in read_result(f"fan_{n}.json.gz", base):
            key = freeze(entry["key"])
            E, p, loops = key
            G = grp(n, key)[0]
            for ray in entry["rays"]:
                d = ray["delta"]
                c = ray["physical"][: len(G) - 1] + [0]
                rho = [z - min(c) for a, z in zip(G, c) for _ in a]
                if max(d, default=0) > 1:
                    assert ray["slope"] == 5 and max(d) == 2
                    profile["higher"] += 1
                    continue
                assert all(t in (0, 1) for t in rho + d)
                total = 1 + sum(rho) + sum(ell * d[E.index(M)] for M, ell in p)
                off = len(E)
                for size, ell, bases, forests in loops:
                    total += max(sum(d[off + i] for i in T) for T in bases)
                    off += size
                assert off == len(d) and ray["slope"] == total <= effective_order(n, key)
                profile["bounded"] += 1
    assert profile == {"bounded": 94020, "higher": 267}, profile
    return dict(profile)


def coverage_check(base):
    report = graphs.check_coverage()
    assert report == read_result("graph_coverage.json", base)
    for sector in (False, True):
        T = bubbles.catalog(sector)
        data = read_result(bubbles.name(sector) + ".json.gz", base)
        assert sum(map(len, T.values())) == len(data)
        for row in data:
            k, n, i = row["id"]
            assert T[k, n][i] == freeze(row["key"])
    return report


def verify(base=RESULTS, ranks=False, catalog=False, deep=False):
    ranks |= deep
    catalog |= deep
    regular = [replay.check(n, base, ranks, catalog) for n in range(3, 7)]
    lesser = lower.verify(base, ranks, catalog)
    sectors = [bubbles.verify(s, base, ranks) for s in (False, True)]
    changes = chart_check.report(base)
    assert digest(changes) == digest(read_result("chart_check.json.gz", base))
    assert sum(s["families"] for s in regular) == 33808
    assert sum(sum(s["slopes"].values()) for s in regular) == 107740
    assert sum(sum(s["pairs"].values()) for s in regular) == 6389
    assert lesser["families"] == 1877 and lesser["rays"] == 3878
    assert sum(sum(g["pairs"].values()) for g in sectors) == 348
    coverage = coverage_check(base) if catalog else read_result("graph_coverage.json", base)
    top = check_bare_highest(base)
    collinear = crosscheck_orders(base)
    ro = read_result("routes_summary.json", base)
    assert ro["record_digest"] == digest(read_result("routes.json.gz", base))
    orbit = orbits.join(base, False)
    assert digest(orbit) == digest(read_result("orbits.json", base))
    a = cuts.algebra()
    cut = read_result("cut_check.json", base)
    assert a == cut["analytic"] and all(float(v["max_residual"]) < 1e-55 for v in cut["numeric"])
    for endpoint in (1, 2):
        import sympy as sp

        for colour in "LR":
            # The other unmeasured hard attachment may be held on a fixed side.
            assert (
                sp.cancel(sum(sp.sympify(t) for s, t in a["terms"].items() if s[endpoint] == colour))
                == 0
            )
    table = read_result("highest_flavour.json", base)
    assert table["NNLO_LL_matches"] == table["SS_log_matches"] == len(table["coefficients"]) == 322
    assert table["coefficients"]["-1"]["L3"] == "13/90"
    assert table["coefficients"]["-1"]["L2"] == "-659/225"
    assert (
        hashlib.sha256((ROOT / "evidence" / "v20ffcol.json").read_bytes()).hexdigest()
        == table["NNLO_SHA256"]
    )
    supplied = read_result("side_replay.json", base)
    assert supplied["archive"] == side_replay.sha(side_replay.ARCHIVE.read_bytes()) == side_replay.SHA
    assert len(supplied["files"]) == 7 and all(f["equal_content"] for f in supplied["files"].values())
    comparison = read_result("side_join.json", base)
    assert (comparison["cuts"], comparison["rays"], comparison["exceptional"]) == (12, 53, 7)
    info = read_result("chains_summary.json", base)
    assert digest(read_result("chains.json.gz", base)) == info["record_digest"]
    assert info["recurrence"] == chain.recurrence()
    count = sum(y["connected"] for y in info["rank_tables"] if y["binary"])
    assert count == 833 and info["rank_through"] == 8
    trio = read_result("threebody_check.json", base)
    assert trio["counts"] == dict(
        rays=13453, common=10817, common_defect=302, same=487, same_defect=210
    )
    example = read_result("order5_example.json.gz", base)
    examples = read_result("order5_summary.json", base)
    reverse = read_result("order5_routes.json.gz", base)
    assert examples == reverse["summary"] and examples["input_digest"] == digest(example)
    assert examples["cuts"] == 29 and examples["rays"] == 176 and examples["adjacent_fives"] == 14
    assert examples["slopes"] == dict(zip("1234567", (29, 16, 15, 30, 54, 14, 18)))
    soft = read_result("soft4_summary.json", base)
    series = read_result("soft4.json.gz", base)
    assert soft["digest"] == digest(series) and len(series) == soft["assignments"] == 18
    assert soft["axes"] == dict(cutpow=137, B=202, mb=210, int=262, aligned=235)
    assert soft["zero_slope_tensor_checks"] == 459
    assert all(c > 0 and t > 0 for c, t in soft["minima"].values())
    for tag, limit in (("soft4_quadrature.json", 3e-6), ("soft4_phases.json", 5e-7)):
        import math

        q = read_result(tag, base)
        assert len(q["rows"]) == 36 and len(q["residual"]) == 6
        for k, pair in q["residual"].items():
            active = [
                s
                for s in q["rows"]
                if ("aligned_" if s["aligned"] else "separated_") + s["assignment"][1:3] == k
            ]
            assert len(active) == soft["by_A"][k[-2:]]
            for y, v in enumerate(pair):
                terms = [s["values"][y] * complex(*s["phase"]) for s in active]
                assert math.isclose(v, abs(sum(terms)) / sum(map(abs, terms)), abs_tol=1e-13)
            assert 0 <= pair[1] < min(limit, pair[0])
    if ranks:
        assert trio == threebody_check.scan(base)
        assert reverse == order5_routes.audit(base, False, True)
    if deep:
        print(
            "Checking hard-label reconstruction, chain ranks, analytic and numerical tests", flush=True
        )
        tmp = ROOT / ".tmp" / ".tmp_n3lo_logs"
        tmp.mkdir(exist_ok=True, parents=True)
        with tempfile.TemporaryDirectory(dir=tmp) as p:
            dest = Path(p)
            assert digest(soft4.profile(base, False)) == digest([soft, series])
            assert routes.audit(dest) == ro
            assert side_join.analyze(dest, False) == comparison
            assert all(float(v["max_residual"]) < 1e-55 for v in cuts.numeric())
            assert flavour.table(dest) == table["coefficients"]
            assert digest(chain.calculate(dest, 8, False)[1]) == digest(info)
    import extensions

    extra = extensions.inspect(base, deep)
    report = dict(
        extensions=extra,
        primary_fan_order=4,
        moving_pole_classification_order=5,
        families=33808,
        rays=107740,
        common_pairs=6389,
        sum_by_slope=[sum(d["slopes"].get(s, 0) for d in regular) for s in range(1, 6)],
        physical_chart=collinear,
        lower_families=lesser["families"],
        lower_rays=lesser["rays"],
        lower_counterterms=top,
        coverage_entries=len(coverage),
        linked=orbit["linked_rays"],
        orbits=orbit["orbits"],
        sectors=[{k: t[k] for k in ("sector", "families", "rays")} for t in sectors],
        high_flavour_coefficients=322,
        soft_tree_tests=count,
        supplied_files_matched=7,
        supplied_graph=(dict(connected=12, rays=53, exceptional=7)),
        cut_sum=a["sum"],
        threebody_pairs=trio["counts"],
        soft4_records=dict(axes=soft["axes"], tensor_checks=459, phase_groups=12),
        order5_example={
            k: examples[k]
            for k in ("cuts", "rays", "slopes", "marked", "adjacent_fives", "pairs", "earlier")
        },
    )
    print("verification passed", report, flush=True)
    return report


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    for x in ("ranks", "catalog", "deep", "record"):
        p.add_argument("--" + x, action="store_true")
    opt = p.parse_args()
    result = verify(opt.out, opt.ranks, opt.catalog, opt.deep)
    if opt.record:
        save_result("verification.json", result, opt.out)
    else:
        assert digest(result) == digest(read_result("verification.json", opt.out))
