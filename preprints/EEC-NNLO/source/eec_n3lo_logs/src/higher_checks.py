"""Reproduce the order-six classification and check its links to the cut tables."""

from fractions import Fraction
from importlib import import_module
from pathlib import Path
import argparse
from common import ROOT, RESULTS, read_result, save_result, digest, freeze
import external

# Dependency order. Extra rank data and rational certificates can be checked separately.
FILES = {
    "trees8": "trees8.json.gz",
    "ring7": "ring7.json.gz",
    "rings6": "rings6.json.gz",
    "double_compare": "double_compare.json.gz",
    "deep_y": "deep_y.json.gz",
    "theta_lift": "theta_lift.json",
    "source_checks": "source_checks.json",
    "extra_routes_rank": "extra_routes_rank.json.gz",
    "extra_routes": "extra_routes.json.gz",
    "serial_extra": "serial_extra.json",
    "hard_extra": "hard_extra.json",
    "single_shapes": "single_shapes.json.gz",
    "pointwise": "pointwise.json",
    "theta6": "theta6.json.gz",
    "loops3_fronts": "loops3_fronts.json",
    "loops3_cones": "loops3_cones.json.gz",
    "loops3_combined": "loops3_combined.json.gz",
    "loops3_match": "loops3_matches.json.gz",
    "loops3_lower": "loops3_lower.json.gz",
    "near_loop": "near_loop.json",
    "recoil_chain": "recoil_chain.json",
    "coefficients": "coefficients.json",
    "theta6_compare": "theta6_compare.json.gz",
    "single_virtual": "single_virtual.json.gz",
    "planar_trees": "planar_trees.json.gz",
    "planar_trees_tripods": "planar_trees_tripods.json.gz",
    "planar7": "planar7.json",
    "planar6t": "planar6t.json.gz",
    "planar6r": "planar6r.json",
    "planar5": "planar5.json.gz",
    "multiplicity6t": "multiplicity6t.json.gz",
    "multiplicity5": "multiplicity5.json.gz",
    "multiplicity6r": "multiplicity6r.json",
    "multiplicity6r_tangent": "multiplicity6r_tangent.json",
    "multiplicity7": "multiplicity7.json.gz",
    "multiplicity8": "multiplicity8.json.gz",
    "flavour_trees": "flavour_trees.json",
    "flavour5": "flavour5.json",
    "flavour6t": "flavour6t.json.gz",
    "flavour6r": "flavour6r.json",
    "bubble_reduction": "bubble_reduction.json",
    "near_ward": "near_ward.json",
    "flavour_core": "flavour_core.json.gz",
    "flavour_core_audit": "flavour_core_audit.json",
    "multiplicity_pair": "multiplicity_pair.json",
    "core_small": "core_small.json.gz",
    "core_eight": "core_eight.json.gz",
    "core_multi8": "core_multi8.json.gz",
    "core_seven": "core_seven.json",
    "six_algebra": "six_algebra.json",
    "single_numerator": "single_numerator.json",
    "hard_single": "hard_single.json",
    "tree_mixed": "tree_mixed.json.gz",
    "ring_mixed": "ring_mixed.json.gz",
    "mixed_slope": "mixed_slope.json",
    "adjacent": "adjacent.json",
    "tree_fixed": "tree_fixed.json.gz",
    "m8_routes": "m8_routes.json.gz",
    "m8_virtual": "m8_virtual.json",
    "m9_routes": "m9_routes.json.gz",
    "m9_virtual": "m9_virtual.json.gz",
    "recoil_real": "recoil_real.json",
    "adjacent_hard": "adjacent_hard.json",
    "hard_m11": "hard_m11.json",
    "fixed_soft": "fixed_soft.json",
    "m11_one": "m11_one.json",
    "m11_ww": "m11_ww.json",
    "m10_routes": "m10_routes.json.gz",
    "m10_routes_face": "m10_routes_face.json.gz",
    "m11_routes": "m11_routes.json.gz",
    "soft_chain": "soft_chain.json",
    "m11_one_ward": "m11_one_ward.json",
    "recoil_real_order": "recoil_real_order.json",
    "m9_virtual_order": "m9_virtual_order.json",
    "exchange_limit": "exchange_limit.json",
    "m10_soft": "m10_soft.json.gz",
    "m11_split_ww": "m11_split_ww.json",
    "m11_insertion_ward": "m11_insertion_ward.json",
    "zero_g_ward": "zero_g_ward.json",
}
USE_BASE = {
    "trees8",
    "rings6",
    "double_compare",
    "deep_y",
    "pointwise",
    "single_shapes",
    "loops3_match",
    "recoil_chain",
    "theta6_compare",
    "single_virtual",
    "planar_trees",
    "planar_trees_tripods",
    "planar7",
    "planar6t",
    "planar6r",
    "planar5",
    "multiplicity6t",
    "multiplicity5",
    "multiplicity6r",
    "multiplicity6r_tangent",
    "multiplicity7",
    "multiplicity8",
    "flavour_trees",
    "flavour5",
    "flavour6t",
    "flavour6r",
    "bubble_reduction",
    "multiplicity_pair",
    "core_small",
    "core_eight",
    "core_multi8",
    "core_seven",
    "hard_single",
    "tree_mixed",
    "ring_mixed",
    "mixed_slope",
    "adjacent",
    "tree_fixed",
    "m8_routes",
    "m9_routes",
    "recoil_real",
    "fixed_soft",
    "m10_routes",
    "m11_routes",
    "soft_chain",
    "recoil_real_order",
    "m9_virtual_order",
    "exchange_limit",
    "m10_soft",
}


def evaluate(name, base, jobs=3, reuse=False, catalog=external.CATALOG, prior=None):
    if name == "extra_routes_rank":
        import extra_routes

        return extra_routes.scan_all(base, min(jobs, 2))
    if name == "loops3_fronts":
        import loops3

        return loops3.exterior()
    if name in ("loops3_cones", "loops3_combined"):
        import loops3

        both = name == "loops3_combined"
        kinds = "T" if both else "KPT"
        return dict(
            kinds=kinds,
            pieces=loops3.scan(kinds, min(jobs, 5), both, base, fresh=not reuse, write=False),
        )
    if name == "loops3_lower":
        import loops3_match

        return loops3_match.lower_check(read_result(FILES["loops3_match"], base), base)
    if name == "theta6":
        import theta6

        return theta6.compute(min(6, jobs), fresh=not reuse)
    if name == "flavour_core_audit":
        import flavour_core

        return flavour_core.audit(read_result(FILES["flavour_core"], base))
    if name == "core_multi8":
        import core_multi8

        return core_multi8.compute(base=base, jobs=min(3, jobs), fresh=not reuse)
    if name == "core_small":
        import core_small

        return core_small.compute(base=base, jobs=min(2, jobs))
    code = import_module(name)
    if name == "m9_routes":
        return code.compute(base=base, reference=prior["domains"]["proof"] if prior else None)
    if name == "m9_virtual":
        return code.audit(base)
    if name == "m10_routes_face":
        return code.compute(base=base, reference=prior)
    if name == "m11_insertion_ward":
        return code.run()
    if name == "m11_one_ward":
        return code.evaluate()
    if name == "m11_one":
        return code.evaluate(base)
    if name == "m8_routes":
        return code.compute(saved=prior, base=base)
    if name == "adjacent":
        return code.compute(base=base, certs=prior["witness"]["extra"] if prior else None)
    if name == "extra_routes":
        return code.assemble(read_result(FILES["extra_routes_rank"], base), base, prior)
    params = {"base": base} if name in USE_BASE else {}
    if name == "ring7":
        params.update(jobs=min(3, jobs), fresh=not reuse, base=base, catalog=catalog)
    if name == "trees8":
        params["jobs"] = jobs
    if name == "deep_y":
        params["reference"] = prior
    return code.compute(**params)


def regenerate(base, jobs=3, reuse=False, catalog=external.CATALOG):
    for key, filename in FILES.items():
        if reuse and (base / filename).is_file():
            continue
        print("rebuild", key, flush=True)
        save_result(filename, evaluate(key, base, jobs, reuse, catalog), base)


def verify_weights(key, d):
    import witness5

    supports, slacks, weights, clear = [], [], [], []
    assert key in ("deep_y", "extra_routes")
    field = "sums" if key == "extra_routes" else "totals"
    for ref in d["witnesses"]:
        rows = freeze(ref["supports"])
        v = list(map(Fraction, ref["weights"]))
        assert len(v) == sum(map(len, rows)) and min(v) > 0
        g = witness5.verify(rows, v)
        assert list(map(str, g)) == ref[field]
        r, x, y, z, w = g
        weights.append(min(v))
        slacks.extend([r - w, r + x - 1, r + y - 1])
        m = len(rows[0][0])
        clear.append(m * z + x + y + (m + 1) * w)
        supports.append(rows)
    assert min(slacks) > 0 and supports == sorted(set(supports))
    assert d["max_clear"] == str(max(clear))
    if key == "extra_routes":
        assert d["support_digest"] == digest(supports)
        assert d["smallest_slack"] == str(min(slacks)) and d["min_weight"] == str(min(weights))
        assert len(supports) == 995 and max(clear) < 8
        assert set(x[-1] for x in d["labels"]) == set(range(len(supports)))
    else:
        assert d["min_slack"] == str(min(slacks + weights))
        assert len(supports) == 411 and max(clear) < 12
        assert set(d["certificate_index"]) == set(range(len(supports)))
    return digest(supports)


def compare_certificates(key, left, right):
    assert verify_weights(key, left) == verify_weights(key, right)
    variable = {"witnesses", "min_slack", "min_weight", "smallest_slack", "max_clear"}
    assert {k: v for k, v in left.items() if k not in variable} == {
        k: v for k, v in right.items() if k not in variable
    }


def inspect(base=RESULTS, deep=False):
    import trees8, ring7

    rd = lambda key: read_result(FILES[key], base)
    trees = rd("trees8")
    for n in (7, 8):
        assert trees8.inspect(n, trees8.read_profiles(n, base), trees[str(n)])
    t = trees["8"]
    assert t["lab"]["pairs"] == 61002920 and t["lab"]["reduced"] == 1553818
    rings = rd("ring7")
    assert rings["profiles"] == trees8.read_profiles(7, base)
    assert rings["check_6"]["pairs"] == 6210 and len(rings["blocks"]) == 164
    assert rings["one_scale"] == ring7.degenerate(base)
    r = ring7.report(rings["profiles"], rings["blocks"])
    assert all(rings["summary"][k] == v for k, v in r.items())
    assert r["counts"]["pairs"] == 4389720 and r["counts"]["rectangles"] == 81802
    assert r["by_units"] == [[1, 1, 4389720]] and r["slopes"][-1] == ["1", "1", "11", 97470]
    assert len(rings["summary"]["witnesses"]) == len(r["by_profile"]) == 37
    if deep:
        assert digest(ring7.witnesses(rings["profiles"], rings["blocks"])) == digest(
            rings["summary"]["witnesses"]
        )
    del rings
    cycles = rd("rings6")
    assert len(cycles["matches"]) == sum(v[-1] for v in cycles["by_slope"]) == 254574
    assert len(cycles["insertions"]) == sum(v[-1] for v in cycles["insertion_counts"]) == 61632
    assert cycles["profiles"] == trees8.read_profiles(6, base) and not cycles["zero_rings"]
    assert all(row[-2] in (8, 9, 10, 11) for row in cycles["by_slope"])
    if deep:
        import rings6

        assert digest(rings6.verify_joint(cycles)) == digest([cycles["by_slope"], cycles["by_maxima"]])
        rings6.verify_drawings(cycles)
    del cycles
    dc = rd("double_compare")
    assert dc["matches_digest"] == digest([q for q in t["matches"] if q[0] == 1655])
    assert len(dc["orbits"]) == 27648 and sum(q[1] for q in dc["orbits"]) == 220860
    assert [dc["by_class"][k] for k in dc["classes"]] == [43200, 83160, 13500, 27000, 27000, 27000]
    assert sum(dc["by_class"].values()) == t["branches"]["11,1,1"][-1]
    for i, *by_class in dc["rows"]:
        assert t["matches"][i][0] == 1655 and t["matches"][i][2] == sum(by_class)
    dy = rd("deep_y")
    assert dy["templates"] == 1215 and sum(dy["cuts"].values()) == 8505
    assert dy["ring_pairs"] == 14580 and dy["tree_pairs"] == 29160
    assert len(dy["green"]) == len(dy["certificate_index"]) == 520
    verify_weights("deep_y", dy)
    extra = rd("extra_routes")
    assert extra["rank_digest"] == digest(rd("extra_routes_rank"))
    assert [extra["rank_counts"][str(n) + ":17"] for n in (6, 7, 8)] == [3780, 12285, 13230]
    assert extra["green_count"] == 1373 and extra["templates"] == 3780
    cv = extra["coverage"]
    assert cv["previous7_count"] + cv["lab7_count"] == cv["bank7_count"] == 97470
    assert cv["previous_overlap"] == {"6": 0, "7": 0}
    assert cv["by_n"]["8"]["orbits"] == 11844
    verify_weights("extra_routes", extra)
    hard = rd("hard_extra")
    assert hard["tests"] == 52920 and hard["cases"] == 7560
    assert all(
        v["lowest_integer_power"] == (4 if k == "111" else 2) for k, v in hard["summary"].items()
    )
    assert rd("serial_extra")["shell"] == 189
    src = rd("source_checks")
    assert src["total"] == 224 and src["total_orders"] == 46233
    ext = rd("theta_lift")["external"]
    assert (ext["dim"], ext["triple_rank"], ext["supplemented_rank"]) == (8, 6, 7)
    single = rd("single_shapes")
    assert single["both"] == 7270920 and single["source_digest"] == t["match_digest"]
    assert single["both"] + dy["tree_pairs"] + dc["totals"]["labelled_pairs"] == t["binary"]
    pt = rd("pointwise")
    assert pt["match_digest"] == t["match_digest"]
    assert pt["counts"]["mismatch"] == 408 and pt["counts"]["compatible_binary"] == 7323372
    theta = rd("theta6")
    assert theta["skeletons"] == 103642 and len(theta["batches"]) == 960
    assert len(theta["records"]) == theta["final"][0] == 254670
    assert len(theta["external"]) == 7 and len(theta["witnesses"]) == 17
    assert theta["final"][3:6] == [232104] * 3
    assert sum(i >= 0 for i in theta["external_id"]) == 232104
    assert [(r[0], r[1], r[2], r[3], r[7], r[-1]) for r in theta["slopes"]] == [
        (8, 1, 0, 1, 23049, 1102680),
        (9, 1, 0, 1, 77409, 3682368),
        (10, 1, 0, 1, 89244, 4262220),
        (11, 1, 0, 1, 37602, 1798200),
        (11, 1, 1, 1, 3585, 170100),
        (14, 1, 0, 1, 1215, 58320),
    ]
    if deep:
        import theta6_verify

        assert digest(theta6_verify.verify(theta)) == digest(theta["witnesses"])
        assert theta6_verify.census() == theta["census"] or digest(theta6_verify.census()) == digest(
            theta["census"]
        )
        for name, value in theta6_verify.external_profiles(theta).items():
            assert digest(value) == digest(theta[name]), name
    del theta
    for k, kind, groups in [("loops3_cones", "KPT", 787), ("loops3_combined", "T", 47)]:
        q = rd(k)
        assert q["kinds"] == kind and len(q["pieces"]) == groups
        assert all(stat[-1] == len(hit) for stat, hit in q["pieces"])
    lo = rd("loops3_match")
    assert (
        len(lo["blocks"]) == 6159 and len(lo["matches"]) == 115443 and len(lo["drawing_checks"]) == 22
    )
    assert lo["labelled_total"] == {"8": 75978, "9": 215622, "10": 377460, "11": 62370}
    assert sum(lo["fixed_label_total"].values()) * 6 == 731430
    assert len(rd("loops3_lower")) == lo["positions"]["theta"]["8"] == 945
    del lo
    assert len(rd("near_loop")["quadrature"]) == 2
    re = rd("recoil_chain")
    assert re["source_checks"] == 216 and re["exchanges"]["total"] == 19440
    assert re["exchanges"]["unmarked_total"] == 159408
    a = rd("coefficients")
    assert a["numeric"]["absolute_error_lt"] == "1e-50"
    assert len(a["checks"]["independent_mzv_checks"]["identities"]) == 25
    assert all(row == ["0"] * 3 for row in a["checks"]["nnlo_differences_L0_L1_L2"].values())
    assert digest(a["coefficients"]) == a["checks"]["coefficients_digest"]
    assert sum(len(row[str(k)]["exact"]) for row in a["coefficients"].values() for k in (4, 5, 6)) == 45
    comparison = rd("theta6_compare")
    assert comparison["deep"]["actual"] == 1215 and comparison["double"]["actual"] == 7128
    assert not comparison["deep"]["absent"] and not comparison["double"]["absent"]
    virtual = rd("single_virtual")
    assert virtual["counts"]["full"] == 1713663
    assert virtual["counts"]["virtual"] + virtual["counts"]["virtual+common"] == 4338
    del virtual
    planar_trees = rd("planar_trees")
    assert planar_trees["6"]["cuts"] == [[4, 135], [5, 405], [6, 405]]
    tri = rd("planar_trees_tripods")
    assert len(tri["certified"]) == 7008 and len(tri["outside"]) == 408 and tri["total"] == 7323372
    assert rd("planar7")["true"]["rectangles"] == [49724, 12370, 19708]
    assert len(rd("planar6t")["proofs"]) == 232104
    assert rd("planar6r")["rows"] == 316206 and len(rd("planar5")["paths"]) == 121905
    del planar_trees, tri
    mt = rd("multiplicity6t")
    assert mt["graph_slopes"] == 213852 and len(mt["records"]) == 32988
    assert len(rd("multiplicity5")["joint_faces"]) == 2970
    mr = rd("multiplicity6r")
    assert mr["pairs_after_pulling"] == 0 and mr["pairs_before_filter"] == 520920
    tangent = rd("multiplicity6r_tangent")
    assert tangent["rank_failures"] == 0 and tangent["signed_ordered_tests"] == 2083680
    assert tangent["vertices_checked"] == 532080 and tangent["any_three_projected_labels_independent"]
    multi7 = rd("multiplicity7")
    assert [multi7[x]["pairs"] for x in ("true", "insertions")] == [178100, 2037]
    multi8 = rd("multiplicity8")
    assert multi8["totals"] == [850310, 486086, 343394280, 604933920]
    assert all(q[-4:] == [0] * 4 for q in multi8["tangents"])
    del mt, mr, multi7, multi8
    ft = rd("flavour_trees")
    for key, n, k in (("five", 13500, 5), ("seven", 4389720, 6), ("eight", 7520940, 6)):
        assert ft[key]["count"] == ft[key]["short_only"] == n == sum(a[-1] for a in ft[key]["table"])
        assert all(4 * (k - 2) - 2 * a[3] - a[4] > 2 * k for a in ft[key]["table"])
    f5 = rd("flavour5")
    assert all(int(v) <= 3 for g in f5["maxima"].values() for z in g.values() for v in z)
    f6t = rd("flavour6t")
    assert f6t["totals"][0] == [0, 0, 113238, 5375124, 11073888]
    assert all(max(a[3], a[4]) <= 3 for a in f6t["maxima"])
    f6r = rd("flavour6r")
    assert f6r["graph_totals"] == [3340212, 115440, 465768]
    assert all(max(a[2], a[3]) <= 3 for a in f6r["maxima"])
    del f6t
    assert rd("bubble_reduction")["common_pair_multiplicity"] == {"1": 118440}
    nw = rd("near_ward")
    assert nw["soft_ward"]["total"] == [0, 0] and nw["fermion"]["signed_ward_contractions"] == 4
    fc = rd("flavour_core")
    assert len(fc["cores"]) == 77 and len(fc["cuts"]) == 1563 and fc["totals"]["orbit_sum"] == 2009
    audit = rd("flavour_core_audit")
    assert audit["source_digest"] == digest(fc) and audit["pairs"] == fc["totals"]["pairs"] == 36044
    mp = rd("multiplicity_pair")
    assert mp["any_three_labels_independent"] and mp["same_mark_lengths_incomparable"]
    assert mp["theta_full_repeated_orbits"] == 32988 and mp["five_fixed_pj_repeated_groups"] == 11430
    sa = rd("six_algebra")
    assert sa["maximum_order"] == 9 and sum(v["tested"] for v in sa["formulas"].values()) == 637
    cs = rd("core_small")
    assert cs["catalogue"] == digest(fc) and not cs["records"]
    assert [cs["controls"][n]["slope"] for n in ("5", "6")] == [8, 11]
    c7 = rd("core_seven")
    assert c7["measurements"] == 9450 and c7["source"] == digest(fc)
    assert [t[-1] for t in c7["totals"]] == [40, 192, 0, 0]
    assert [t[-1] for t in c7["unchecked_union_rank_totals"]] == [40, 192, 0, 0]
    assert all(d == 2 for _, k, d, _ in c7["direct_coranks"] if k >= 7)
    assert sum(num for _, k, d, num in c7["direct_coranks"] if k >= 7) == 2800
    c8 = rd("core_eight")
    assert not c8["hits"] and c8["summary"]["lab"] == 66082 and c8["summary"]["active"] == 31588
    c8m = rd("core_multi8")
    assert c8m["source_digest"] == digest(fc) and not c8m["matches"]
    assert c8m["verify"]["by_loops"] == [[2, 3770, 2020], [3, 0, 0]]
    assert sum(row["N"] * (row["N"] - 1) // 2 for row in fc["cuts"]) == 36044
    hs = rd("hard_single")
    assert (
        hs["lorentz"]["dot"] == -10
        and sum(x["records"] for x in hs["real_with_ring"].values()) == 919701
    )
    tm = rd("tree_mixed")
    assert [sum(row[k] for row in tm["summary"]) for k in (3, 4, 6, 10)] == [
        62834,
        45146880,
        11358,
        25702,
    ]
    assert {tuple(r[:3]) for r in tm["summary"] if r[6]} == {(9, 11, 2)}
    rm = rd("ring_mixed")
    assert [sum(r[-1] for r in rm[key]["by_pair"]) for key in ("true", "insertions")] == [102488, 828]
    assert sum(r[-1] for r in rm["true"]["common_dims"] if r[-2] == 2) == 11484
    mx = rd("mixed_slope")
    assert sum(r[-1] for r in mx["five"]["counts"]) == 81450
    assert sum(r[-1] for r in mx["theta"]["counts"] if r[:-1] == ["sd", 9, 11, 1, 3, 2]) == 90720
    sn = rd("single_numerator")
    assert sn["directions_checked"] == 180 and sn["gamma_orders"]["D2"] == 220
    assert sn["ordinary_node_factor"]["11"] == 907200
    adj = rd("adjacent")
    assert adj["witness"]["canonical"] == 189810 and len(adj["witness"]["extra"]) == 8
    tf = rd("tree_fixed")
    assert sum(len(v["checks"]) + len(v["pure"]) for v in tf["records"]) == 578
    m8 = rd("m8_routes")
    assert m8["total"] == 105386346 and sum(len(v["witnesses"]) for v in m8["records"].values()) == 28
    hv = rd("m8_virtual")
    assert hv["pairs"] == 603 and hv["labelled_W_tests"] == 3618 and hv["cones_per_pair_total"] == 38232
    m9 = rd("m9_routes")
    assert len(m9["records"]) == 153834 and sum(r[0] for r in m9["summary"].values()) == 1626840
    assert len(m9["domains"]["proof"]) == 190
    assert rd("m9_virtual")["totals"]["axes"] == 196400 and rd("m9_virtual_order")["total"] == 161406
    assert sum(r[2] for r in rd("recoil_real")["classes"]) == 149040
    assert rd("recoil_real_order")["tested_pairs"] == 495
    del m9
    m10 = rd("m10_routes")["summary"]
    assert [m10[k] for k in ("routes", "present", "extra", "both", "common")] == [
        145125,
        1604340,
        453006,
        4887,
        22220,
    ]
    face = rd("m10_routes_face")
    assert len(face["rows"]) == 700
    assert sum(r[2] for r in face["totals"]) == m10["present"] + m10["extra"]
    soft = rd("m10_soft")["totals"]
    exch = rd("exchange_limit")["totals"]
    assert sum(v["directions"] for v in soft.values()) == 34163
    assert sum(v["alpha"] + v["time"] for v in soft.values()) == 5042
    assert sum(v["original"] for v in soft.values()) + exch["actual"] == m10["present"]
    assert sum(v["extra"] for v in soft.values()) + exch["extra"] == m10["extra"]
    assert rd("adjacent_hard")["critical_totals"] == {"open": 224, "closed": 270}
    assert len(rd("fixed_soft")["surviving_labels"]) == 2
    m11 = rd("m11_routes")
    assert m11["highest"] == [[7, 12960], [8, 121230]] and m11["rank_mod2"] == 20
    assert sum(v[2] for v in m11["by_style"].values()) == 1361070
    assert sum(v[-1] for v in m11["real_chain"]) == 321453
    del m11
    sc = rd("soft_chain")
    assert [sc["catalogue"][k] for k in ("C0", "C1", "one")] == [74520, 146070, 67500]
    assert sc["hard"]["leading_residues"] == 72 and rd("hard_m11")["axes_tested"] == 205065
    assert rd("m11_one")["hard"]["tests"] == 18900
    assert rd("m11_one_ward")["hard"]["accepted"] == 4320
    assert rd("m11_insertion_ward")["oriented"]["grouped"] == 12960
    assert len(rd("m11_ww")["aa"]) == 10 and rd("m11_split_ww")["mother_g_samples"] == 126
    assert rd("zero_g_ward")["tables"]["substitution_checks"] == 585
    if deep:
        import near_bound, m11_d, m11_split_d, mixed_ward

        assert mixed_ward.check() == {"phases": 1215, "gaussian": 4, "moments": 240}
        assert m11_split_d.check()["mixed"] == "1/6"
        m11_d.check()
        assert str(near_bound.color()) == "-3/4"
        assert tuple(map(str, near_bound.harmonic())) == ("4", "1/45", "1/168")
        near_bound.spin()
        near_bound.soft()
        for k in FILES:
            if k in ("trees8", "ring7", "rings6", "theta6", "loops3_cones", "loops3_combined"):
                continue  # Full enumeration belongs to regenerate().
            print("order six check", k, flush=True)
            prior = rd(k)
            rep = evaluate(k, base, prior=prior)
            assert digest(rep) == digest(prior), (k, digest(rep), digest(prior))
    return dict(
        tree8_rows=7416,
        tree8_pairs=t["binary"],
        ring7=4389720,
        independent_cycles6=254574,
        deep_y=1215,
        source_matrices=224,
        source_orders=46233,
        extra_labels=3780,
        extra_witnesses=995,
        hard_extra_cases=7560,
        marked_pairs=220860,
        incompatible_rows=408,
        theta_orbits=232104,
        loop3_count=731430,
        coefficient_sample=45,
        pair_tests7=180137,
        tangent_vertices6r=532080,
        flavour_cores=77,
        flavour_cut_pair_count=36044,
        third_flavour_candidates=0,
        sixth_order_branches=[1, 2, 3, 4, 5, 6, 8, 9, 10, 11],
        moment_rules=637,
        mixed_tree_pairs=62834,
        mixed_ring_pairs=103316,
        single_directions=180,
        adjacent_supports=189810,
        tree_fixed_subsets=578,
        m8_axes=105386346,
        m8_virtual_cones=38232,
        m9_records=1626840,
        m9_groups=153834,
        m10=m10,
        m10_spectral_directions=34163,
        m11_templates=134190,
        m11_cuts=1361070,
        m11_insertion_channels=12960,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    p.add_argument("--jobs", type=int, default=3)
    p.add_argument("--deep", action="store_true")
    p.add_argument("--rebuild", action="store_true")
    p.add_argument("--resume", action="store_true")
    args = p.parse_args()
    if args.rebuild:
        regenerate(args.out, args.jobs, args.resume)
    print(inspect(args.out, args.deep))
