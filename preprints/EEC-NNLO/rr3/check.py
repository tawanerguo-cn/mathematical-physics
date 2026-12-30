"""Reassemble the four-parton cluster contribution to the z^(1+3b) branch.

The ten support tables are inputs. This code checks their coverage and adds
their exact Laurent coefficients. It does not integrate the underlying cuts.
Use the packages in ../source/eec_nnlo/requirements.txt. Run without -O.
"""
import hashlib
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
ARCHIVE = HERE.parent / "source/eec_nnlo"
RESULTS = ARCHIVE / "results"
sys.path.insert(0, str(ARCHIVE / "src"))
from v20rjoin import COLORS, exact, source, sp, weights

if not __debug__:
    raise RuntimeError("The checks require assertions. Run Python without -O.")


def verified_tables():
    raw = (RESULTS / "v22r3join.json").read_bytes()
    assert hashlib.sha256(raw).hexdigest() == "7f8c962bf826797adbc9ed371e7264e22be930b3a704e5419c4008d5898422e2"
    ref = json.loads(raw)
    assert ref["complete"] and ref["colors"] == list(COLORS)
    assert ref["weights"] == list(map(str, weights))
    files = {}
    extra = set()
    for name, digest in ref["sha256"].items():
        path = RESULTS / name
        if not path.is_file():
            path = HERE / "inputs" / name
            extra.add(name)
        raw = path.read_bytes()
        assert hashlib.sha256(raw).hexdigest() == digest, name
        if name.endswith(".json"):
            files[name[:-5]] = json.loads(raw)
    assert len(ref["sha256"]) == 18
    assert extra == {p.name for p in (HERE / "inputs").glob("*.json")} and len(extra) == 10
    return ref, files


def coverage(table):
    # The archived partition assigns each original support to one family.
    seen = set()
    counts = defaultdict(Counter)
    for index, _, _, powers, color, family, count in table["rows"]:
        key = index, tuple(powers), color
        assert key not in seen and count > 0 and 0 <= color < len(COLORS)
        seen.add(key)
        counts[family][str(color)] += count
    assert len(seen) == 8148
    counts["seven"].update(counts.pop("beam"))
    assert len(counts) == 10
    return {name: dict(row) for name, row in counts.items()}


def table_counts(t):
    """Recover the support-by-color histogram separately from the ten tables."""
    def histogram(rows):
        result = Counter()
        for row in rows:
            result.update(row["by_color"])
        return result

    return {
        "one": histogram(t["v21rfone_answer"]["input_groups"]),
        "square": histogram(t["v21rfsquare_N2_answer"]["audit"].values()),
        "dbl": {str(COLORS.index(c)): n for c, n in t["v21rfdbl_2_total"]["counts"].items()},
        "native": {i: v["count"] for i, v in t["v21rfnative_2_native"]["values"].items()},
        "seven": t["v21rfseven_all"]["counts"],
        "twin": histogram(t["v21rftwin_2"]["audit"]),
        "full": {str(i): n for i, n in enumerate(t["v21rffin_2"]["counts"])},
        "thirteen": {i: v["rows"] for i, v in
                     t["v21rfthirteen_summary"]["tables"]["native"]["by_color"].items()},
        "cross": t["v22r3cross"]["counts"],
        "cycles": t["v21rfcycle_answer"]["counts"],
    }


def laurent(row, powers=None):
    if isinstance(row, list):
        row = dict(zip(powers, row, strict=True))
    data = {int(k): exact(v) for k, v in row.items()}
    assert set(data) <= set(range(-7, 1))
    return Counter(data)  # Read missing powers as zero. Never add Counters with signed values.


def components(t, i, c):
    a = t["v21rfone_answer"]
    yield "one", laurent(a["K_b"][c], a["powers"])
    a = t["v21rfsquare_N2_answer"]
    yield "square", laurent(a["b"][a["colors"].index(c)], a["powers"])
    a = t["v21rfdbl_2_total"]
    yield "dbl", laurent(a["values"][c], a["powers"])
    a = t["v21rffin_2"]
    yield "full", laurent(a["K"][a["colors"].index(c)], a["powers"])
    key = str(i)
    a = t["v21rfnative_2_native"]["values"]
    if key in a:
        assert a[key]["color"] == c
        yield "native", laurent(a[key]["b"])
    yield "seven", laurent(t["v21rfseven_all"]["b"][key])
    a = t["v21rftwin_2"]
    yield "twin", laurent(a["b"][key], a["powers"])
    a = t["v21rfthirteen_summary"]["tables"]["native"]["by_color"]
    if key in a:
        assert a[key]["label"] == c and a[key]["known_rows"] == a[key]["rows"]
        yield "thirteen", laurent(a[key]["b"])
    a = t["v22r3cross"]["values"]
    if key in a:
        row = a[key]
        parts = [laurent(v) for family in ("descendants", "high") for v in row[family].values()]
        assert len(row["descendants"]) == 9
        total = laurent(row["b"])
        assert all(sp.expand(sum(p[k] for p in parts) - total[k]) == 0 for k in range(-7, 1))
        yield "cross", total
    a = t["v21rfcycle_answer"]["b"]
    if key in a:
        yield "cycles", laurent(a[key])


def virtual(t, color):
    entries = {}
    for c, n, j, k, value in t["terms"]:
        if c == color:
            assert n == 1 and j == 0 and k not in entries
            entries[k] = value
    return laurent(entries)


def main():
    ref, t = verified_tables()
    counts = coverage(t["v21rfour_coverage"])
    assert counts == ref["coverage"]
    actual = table_counts(t)
    assert counts.keys() == actual.keys()
    for family in counts:
        assert Counter(actual[family]) == Counter(counts[family]), family
    records = sum(sum(row.values()) for row in counts.values())
    assert records == ref["records"] == 11694826
    vv = source(1)
    logs = []
    for i, c in enumerate(COLORS):
        parts = dict(components(t, i, c))
        saved = ref["components"][c]
        assert parts.keys() == saved.keys()
        for name, row in parts.items():
            assert row == laurent(saved[name]), (c, name)
            assert counts[name].get(str(i), 0) or not any(row.values())
        K = laurent(ref["K_b"][c])
        branch = laurent(ref["spectrum_b"][c])
        for k in range(-7, 1):
            value = sp.expand(sum(row[k] for row in parts.values()))
            assert value == K[k] and sp.expand(value - 16 * branch[k]) == 0, (c, k)
        r2 = laurent(t["v21rr2"]["powers"]["4"][c]["Z"])
        v2 = virtual(t["v21r10_m2"], c)
        v3 = virtual(t["v21r11_sum"], c)
        old = t["v21rjoin_partial"]["coefficients"][c]
        middle = laurent(old["middle"])
        for k in range(-7, 1):
            assert sp.expand(r2[k] + v2[k] - middle[k]) == 0
            if k <= -2:
                pole = exact(old["required_outer_poles"][str(k)][1])
                assert sp.expand(branch[k] + v3[k] - pole) == 0
        # Eliminate the slope-one simple pole by pole cancellation.
        log = vv[c, 0, 1] - vv[c, -1, 0] + middle[-1] + 2 * (branch[-1] + v3[-1])
        assert sp.expand(log - exact(ref["physical_zlog"][c]["single_log"])) == 0
        logs.append(log)
    total = sum(w * v for w, v in zip(weights, logs, strict=True))
    assert sp.expand(total - exact(ref["physical_zlog"]["nf5"]["single_log"])) == 0
    print(f"18 input hashes verified. Coverage agrees for 8148 support keys and {records} records.")
    print(f"7 Laurent rows and 7 single logs verified. Five-flavor z log(z) term: {sp.N(total, 14)}")


if __name__ == "__main__":
    main()
