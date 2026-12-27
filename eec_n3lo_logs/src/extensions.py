"""Checks for the higher-order extensions. The short check needs no C++ binaries."""

from pathlib import Path
from importlib import import_module
import argparse
from common import ROOT, RESULTS, read_result, save_result, digest
import external


MODULES = {
    "nested": "nested.json",
    "nested_mark": "nested_mark.json",
    "harmonic_test": "harmonic_test.json",
    "marked_tree": "marked_tree.json",
    "double_soft": "double_soft.json",
    "soft6_gamma": "soft6_gamma.json",
    "spin_colour": "spin_colour.json",
    "fermion_flow": "fermion_flow.json",
    "attachments": "attachments.json",
    "soft_endpoint": "soft_endpoint.json",
    "closure": "closure.json",
    "high_logs": "highest_5_6.json.gz",
    "mixed_moments": "mixed_moments.json",
    "flavour_constants": "flavour_constants.json",
    "hard_power": "hard_power.json",
    "tree_routes": "tree_routes.json",
    "witness5": "witness5.json.gz",
    "moving_join": "moving_join.json.gz",
    "double_routes": "double_routes.json.gz",
    "shared_routes": "shared_routes.json.gz",
    "hard_six": "hard_six.json",
    "same_arm": "same_arm.json",
    "profiles8": "profiles8.json.gz",
}
READ_BASE = {"marked_tree", "closure", "high_logs", "tree_routes", "moving_join", "profiles8"}
ROUTES = {"double_routes", "shared_routes"}


def evaluate(mod, base, prior=None, catalog=external.CATALOG, jobs=3):
    code = import_module(mod)
    params = {"base": base} if mod in READ_BASE else {}
    if mod == "moving_join":
        params["catalog"] = catalog
    if mod in ROUTES or mod in ("witness5", "moving_join"):
        params["reference"] = prior
    if mod in ROUTES:
        params["jobs"] = jobs
    if mod == "profiles8":
        params["jobs"] = min(3, jobs)
    return code.compute(**params)


def regenerate(base, jobs=3, reuse=False, renew_catalog=False):
    """Recompute the extensions. Do not copy derived moving-pole matches."""
    catalog = external.CATALOG
    if renew_catalog:
        import target_catalog

        catalog = base / "order5_catalog"
        for n in range(4, 8):
            target_catalog.mainsets(n, 5, catalog, reuse)
            for part in ("banks", "support"):
                name = f"order5_N{n}_{part}.json.gz"
                assert digest(read_result(name, catalog)) == digest(read_result(name, external.CATALOG))
    for step, names in [
        ("profiles", ["order_profiles.json.gz"]),
        ("trees", ["tree_fibre.json.gz"]),
        ("rings", ["ring_bound.json", "ring_fibre.json.gz"]),
        ("theta", ["theta_fibre.json.gz"]),
    ]:
        if not reuse or not all((base / q).is_file() for q in names):
            print("search", step, flush=True)
            external.run(base, catalog, [step], jobs=jobs)
    for name, file in MODULES.items():
        if reuse and (base / file).is_file():
            continue
        print("evaluate", name, flush=True)
        save_result(file, evaluate(name, base, catalog=catalog, jobs=jobs), base)
    import higher_checks
    higher_checks.regenerate(base, jobs, reuse, catalog)


def verify_routes(row):
    """Check all strict rational certificates and their use by the cut table."""
    from fractions import Fraction
    from collections import Counter
    import witness5
    import common

    found = Counter()
    minima = []
    slacks = []
    ceilings = []
    catalogue = []
    for ref in row["witnesses"]:
        key = common.freeze(ref["supports"])
        n = 2 + len(key[0][0])
        assert ref["n"] == n
        found[str(n)] += 1
        weights = list(map(Fraction, ref["weights"]))
        t, u, v, d, w = witness5.verify(key, weights)
        assert list(map(str, (t, u, v, d, w))) == ref["totals"]
        minima.append(min(weights))
        slacks.extend([t - w, t + u - 1, t + v - 1])
        ceilings.append((n - 2) * d + u + v + (n - 1) * w)
        catalogue.append(key)
    assert catalogue == sorted(set(catalogue))
    assert digest(catalogue) == row["support_digest"]
    assert dict(found) == row["supports_by_n"]
    assert len(catalogue) == row["distinct_support"]
    assert row["smallest_weight"] == str(min(minima))
    assert row["smallest_slack"] == str(min(slacks))
    assert row["max_clear"] == str(max(ceilings))
    count = Counter()
    seen = set()
    for name, place, left, right, cuts in row["labels"]:
        assert len({word for word, i in cuts}) == len(cuts)
        for word, i in cuts:
            assert 0 <= i < len(catalogue)
            count[name, str(row["witnesses"][i]["n"])] += 1
            seen.add(i)
    assert len(row["labels"]) == row["templates"]
    assert len(seen) == len(catalogue)
    assert dict(count) == {
        (name, n): val
        for name, sub in row["census"].items()
        for n, val in sub.items()
        if n != "not_extreme"
    }
    assert dict(sum((Counter(s) for s in row["census"].values()), Counter())) == row["totals"]


def verify_six(data, profiles, deep=False):
    from collections import Counter
    from itertools import combinations
    from math import gcd
    from profiles8 import check_orbits

    for name, sizes, number in [
        ("double_routes", [1215, 4455, 5400, 7425], 511),
        ("shared_routes", [2700, 9450, 10800, 15390], 537),
    ]:
        row = data[name]
        verify_routes(row)
        assert row["totals"] == dict(zip(("6", "7", "8", "not_extreme"), sizes))
        assert row["distinct_support"] == number
    hard = data["hard_six"]
    assert hard["tests"] == 2835 and sum(q for _, q in hard["boundary_fermions"]) == 12960
    assert {k: v["lowest_integer_power"] for k, v in hard["summary"].items()} == {
        format(j, "03b"): (4 if j == 7 else 2) for j in range(1, 8)
    }
    same = data["same_arm"]
    assert same["length"] == 9 and sum(row["comparisons"] for row in same["checks"]) == 30
    assert all(row["relative_below"] == "1e-36" for row in same["checks"])
    table = data["profiles8"]
    assert table["7_check"]["sha256"] == digest(profiles["7"]["profiles"])
    raw = table["8"]["profiles"]
    assert digest(raw) == table["8"]["sha256"]
    assert raw == sorted(raw) and len(raw) == table["8"]["stats"]["accepted"] == 2589
    assert len({digest(q) for q in raw}) == len(raw)
    assert Counter(p[0][1] for x, p in raw) == {1: 2134, 2: 417, 3: 38}
    assert sum(bool(x[0] and x[1]) for x, p in raw) == 655
    if deep:
        check_orbits(8, table["8"]["stats"])
        for x, p in raw:
            assert min(x) == 0 and x[0] + x[1] > 0 and p[0][1] > 0
            assert gcd(*x, *sum(p, [])) == 1
            assert min(x[i] + p[0][i] for i in range(1, 8)) == 0
            assert all(p[i][i] == 0 for i in range(8))
            assert all(p[i][j] == p[j][i] for i, j in combinations(range(8), 2))
            assert all(
                sorted([p[i][j], p[j][k], p[i][k]])[1] == min(p[i][j], p[j][k], p[i][k])
                for i, j, k in combinations(range(8), 3)
            )
            assert external.max_table(8, x, p)
    return dict(
        y_placements=56,
        y_representatives=29,
        y_labels=3915,
        y_extreme_cuts=34020,
        y_nonextreme_cuts=22815,
        strict_certificates_by_table=[511, 537],
        hard_power_tests=2835,
        same_arm_comparisons=30,
        external_eight=2589,
    )


def inspect(base=RESULTS, deep=False):
    """Verify all references, with optional reconstruction of the classifications."""
    profiles = read_result("order_profiles.json.gz", base)
    trees = read_result("tree_fibre.json.gz", base)
    rings = read_result("ring_fibre.json.gz", base)
    theta = read_result("theta_fibre.json.gz", base)
    bounds = read_result("ring_bound.json", base)
    assert [len(profiles[str(n)]["profiles"]) for n in range(4, 8)] == [0, 2, 17, 164]
    for n in ("5", "6", "7"):
        v = trees[n]
        assert v["profiles"] == profiles[n]["profiles"]
        assert len(v["matches"]) == v["summary"][-1]
        assert v["summary"][1] == sum(x[-1] for x in v["by_profile"])
    assert [len(trees[str(n)]["matches"]) for n in range(5, 8)] == [0, 0, 13500]
    assert not rings["5"]["matches"] and len(rings["6"]["matches"]) == 6210
    assert len(theta["matches"]) == theta["summary"][-1]
    assert theta["summary"] == [15465, 12846, 14521236, 242, 22310, 6448, 480]
    assert sum(v[1] for x in bounds.values() for v in x["blocks"]) == 9945
    assert sum(v[2] for x in bounds.values() for v in x["blocks"]) == 49674
    assert all(q[2] == q[3] for x in bounds.values() for q in x["blocks"])
    assert sum(z[2] for z in trees["7"]["by_profile"]) == 60922431
    for n, expected in ((4, 58969), (5, 145416), (6, 240326), (7, 244221)):
        z = read_result(f"order5_N{n}_support.json.gz", external.CATALOG)
        assert len(z["entries"]) == expected
        del z
    data = {key: read_result(name, base) for key, name in MODULES.items()}
    assert data["tree_routes"]["input_digest"] == digest(trees["7"])
    assert data["tree_routes"]["totals"] == {"5": 1890, "6": 6210, "7": 13500}
    assert data["tree_routes"]["spectral_kinks"] == 1350
    assert data["moving_join"]["5"]["coincident"] == [[33, 34], [253, 254], [269, 270]]
    assert data["moving_join"]["5"]["orbits"] == 477
    assert [data["moving_join"][n]["labelled"] for n in ("5", "6")] == [5670, 6210]
    assert data["high_logs"]["input_digest"] == digest(read_result("highest_flavour.json", base))
    assert data["high_logs"]["by_n"]["-1"]["5"]["LL"] == "32/405"
    assert data["high_logs"]["by_n"]["-1"]["6"]["LL"] == "10/243"
    assert len(data["high_logs"]["by_n"]) == 322
    assert data["mixed_moments"]["exact_section7_comparisons"] == 12
    assert data["flavour_constants"]["checks"]["archived_nnlo"] == 5
    assert data["flavour_constants"]["checks"]["coefficients_digest"] == digest(
        data["flavour_constants"]["coefficients"]
    )
    assert data["hard_power"]["tests"] == 60480
    assert min(r["lowest_twice_power"] for r in data["hard_power"]["summary"].values()) == 2
    assert (
        data["mixed_moments"]["coefficients"]["-1"]["logs"]["a4_L1"]
        == data["mixed_moments"]["collinear_a4_L1"]
    )
    assert data["soft_endpoint"]["leading_over_i_pi"] == {"A": "-1/240", "N": "1/60"}
    assert data["closure"]["interpolation"]["moments"][5] == "1/120"
    assert sum(r["axes"] for r in data["closure"]["lower"].values()) == 96749
    report6 = verify_six(data, profiles, deep)
    import higher_checks
    report6["catalogues"] = higher_checks.inspect(base, deep)
    for name in MODULES:
        if name == "profiles8":
            continue  # Search reruns with --rebuild. Rank checked above.
        if not deep and name not in ("closure", "witness5", "moving_join", "hard_power"):
            continue
        prior = data[name]
        print("extension check", name, flush=True)
        # The saved positive rational certificate is verified without its optimizer.
        expected = evaluate(name, base, None if deep and name == "moving_join" else prior)
        assert digest(expected) == digest(prior), (name, digest(expected), digest(prior))
    return dict(
        tree_profiles=164,
        tree_directions=13500,
        ring_directions=6210,
        ring_bound_checks=49674,
        theta_cones=theta["summary"][0],
        theta_records=len(theta["matches"]),
        theta_orbits=477,
        virtual_reconstructed={n: obj["labelled"] for n, obj in data["moving_join"].items()},
        moving_templates=4185,
        strict_witnesses=199,
        lower_energy_labels=96749,
        high_flavour_orders=[5, 6],
        high_flavour_rows=322,
        mixed_moment_checks=13,
        constant_checks=15,
        hard_power_checks=60480,
        order6=report6,
        physical_scope="The tests check the finite inputs, not the analytic continuation or soft bounds.",
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, default=RESULTS)
    ap.add_argument("--deep", action="store_true")
    ap.add_argument("--rebuild", action="store_true")
    ap.add_argument("--fresh-catalog", action="store_true")
    ap.add_argument("--resume", action="store_true")
    ap.add_argument("--jobs", type=int, default=3)
    cfg = ap.parse_args()
    if cfg.rebuild:
        regenerate(cfg.out, cfg.jobs, cfg.resume, cfg.fresh_catalog)
    print(inspect(cfg.out, cfg.deep))
