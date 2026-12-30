"""Regenerate graph supports, rays, comparisons and columns in a separate directory."""

import argparse
import os
from pathlib import Path
import sys
import subprocess
import time

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
from common import ROOT, RESULTS, read_result, save_result, digest
import graphs, replay, lower, bubbles, chart_check, routes, orbits, cuts, flavour, side_replay, side_join, chain
import order5_example, order5_routes, threebody_check, soft4, soft4_quad
import verify, extensions


def regenerate(base, jobs, resume=False):
    start = time.perf_counter()
    base = base.resolve()
    assert jobs > 0
    if base == ROOT or base == RESULTS or RESULTS in base.parents:
        raise ValueError("Select a separate output directory for a fresh run.")
    if not resume and base.exists() and any(base.iterdir()):
        raise ValueError("Output directory is not empty. Choose another one or pass --resume.")
    lib = ROOT / "build" / ("dd24.dll" if sys.platform == "win32" else "dd24.so")
    if not lib.is_file():
        subprocess.run([sys.executable, "-B", str(ROOT / "src" / "build.py")], check=True)
    base.mkdir(exist_ok=True, parents=True)

    def log(*items):
        print(round(time.perf_counter() - start, 1), *items, flush=True)

    log("graph cover")
    save_result("graph_coverage.json", graphs.check_coverage(), base)
    for n in (3, 4, 5, 6):
        log("discover rays for multiplicity", n)
        replay.construct(n, jobs, base, resume)
    log("lower orders")
    lower.generate(base, jobs)
    for sg in (False, True):
        log("flavour sector", bubbles.name(sg))
        bubbles.generate(sg, base, jobs, resume)
    log("chart and three-particle identities")
    save_result("chart_check.json.gz", chart_check.report(base), base)
    save_result("threebody_check.json", threebody_check.scan(base), base)
    log("labels and seven-cut orbits")
    routes.audit(base)
    orbits.join(base)
    cuts.calculate(base)
    flavour.table(base)
    log("replay of the supplied example")
    side_replay.rerun(base)
    side_join.analyze(base)
    log("chains")
    chain.calculate(base, 8, True)
    log("all cuts for the order-five example")
    order5_example.generate(base, jobs, resume)
    order5_routes.audit(base)
    log("four-leaf soft tree and the two numerical phase tests")
    soft4.profile(base)
    soft4_quad.check(base, (4, 8))
    soft4_quad.check(base, (5, 10), noninteger=True)
    log("higher orders and moving-pole classification")
    extensions.regenerate(base, jobs, resume, renew_catalog=True)
    log("verification")
    info = verify.verify(base)
    save_result("verification.json", info, base)
    log("finished", base)
    return info


def compare(base, reference=RESULTS):
    # Compare decoded objects. The external example records the local software
    # versions and OS line endings, which do not enter the physics checks.
    reports = sorted(p.name for p in reference.iterdir() if p.name.endswith((".json", ".json.gz")))
    other = sorted(p.name for p in base.iterdir() if p.name.endswith((".json", ".json.gz")))
    assert reports == other, (reports, other)
    results = {}
    for name in reports:
        a = read_result(name, reference)
        b = read_result(name, base)
        if name == "side_replay.json":
            assert a["archive"] == b["archive"] and set(a["files"]) == set(b["files"])
            assert all(v["equal_content"] for x in (a, b) for v in x["files"].values())
            assert {k: v["original"] for k, v in a["files"].items()} == {
                k: v["original"] for k, v in b["files"].items()
            }
        elif name in ("soft4_quadrature.json", "soft4_phases.json"):
            import math

            assert all(a[k] == b[k] for k in ("h", "e", "orders"))
            assert len(a["rows"]) == len(b["rows"]) == 36
            for s, t in zip(a["rows"], b["rows"]):
                assert all(s[k] == t[k] for k in ("word", "assignment", "aligned", "charts"))
                assert all(
                    math.isclose(x, y, abs_tol=1e-11, rel_tol=5e-11)
                    for k in ("values", "phase")
                    for x, y in zip(s[k], t[k])
                )
            assert max(q[-1] for q in b["residual"].values()) < 3e-6
        elif name in ("extra_routes.json.gz", "deep_y.json.gz"):
            import higher_checks
            higher_checks.compare_certificates(name.split(".")[0],a,b)
        elif name == "witness5.json.gz":
            import witness5

            assert a["projected_digest"] == b["projected_digest"]
            for ref in (a, b):
                assert digest(witness5.compute(ref)) == digest(ref)
        elif name in ("double_routes.json.gz", "shared_routes.json.gz"):
            for ref in (a, b):
                extensions.verify_routes(ref)
            for key in ("labels", "totals", "green_digest", "support_digest", "census"):
                assert a[key] == b[key], (name, key)
        elif name == "cut_check.json":
            assert a["analytic"] == b["analytic"] and len(a["numeric"]) == len(b["numeric"])
            for x, y in zip(a["numeric"], b["numeric"]):
                assert all(x[t] == y[t] for t in ("b", "alpha", "beta", "gamma", "integral"))
                assert float(y["max_residual"]) < 1e-55
        else:
            assert digest(a) == digest(b), (name, digest(a), digest(b))
        results[name] = dict(identical_object=digest(a) == digest(b), sha256=digest(b))
    print("All decoded records matched:", len(results), flush=True)
    return results


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--jobs", type=int, default=3)
    p.add_argument("--out", type=Path, default=ROOT / "recomputed")
    p.add_argument("--resume", action="store_true")
    p.add_argument("--compare-only", action="store_true")
    opt = p.parse_args()
    if not opt.compare_only:
        regenerate(opt.out, opt.jobs, opt.resume)
    compare(opt.out)
