"""Exact LL and NLL coefficients at any requested order in the highest-flavour channel."""

import argparse, json
from pathlib import Path

import sympy as sp

from common import ROOT, RESULTS, save_result, read_result, digest


def towers(m, q, old):
    """m=k-1>=2, q is one row of the four-loop table. See Eqs. (1) and (18)."""
    assert m >= 2
    d = sp.Rational(2, 3)
    P = sp.Rational(q["P_rational"]) + q["P_zeta2"] * sp.zeta(2)
    S = sp.Rational(q["S"])
    U = sp.Rational(q["SS_21"]) - 2 * d * sp.Rational(q["SS_10"])
    LL = d ** (m - 1) * (P + m * S)
    NLL = m * sp.Rational(1, 2) * d ** (m - 2) * (old + (m - 2) * U)
    return sp.expand(LL), sp.expand(NLL)


def compute(base=RESULTS, orders=(5, 6)):
    ref = read_result("highest_flavour.json", base)
    known = json.loads((ROOT / "evidence/v20ffcol.json").read_text(encoding="utf-8"))["coefficients"]
    assert set(known) == set(ref["coefficients"]) and len(known) == 322
    d = sp.Rational(2, 3)
    data = {}
    assert len(set(orders)) == len(orders) and min(orders) >= 3
    for idx in range(-1, 321):
        n = str(idx)
        row = ref["coefficients"][n]
        old = sp.sympify(known[n][1])
        q_prev = towers(3, row, old)
        assert tuple(map(str, q_prev)) == (row["L3"], row["L2"])
        out = {}
        for k in orders:
            m = k - 1
            ll, nll = towers(m, row, old)
            assert ll != 0
            # Affine interpolation in m from m=2,3, independently of the SS column.
            for j, z in enumerate((ll, nll)):
                scale = lambda i: d**i * (i if j else 1)
                v2 = sp.sympify(known[n][2 - j]) / scale(2)
                v3 = q_prev[j] / scale(3)
                assert sp.expand(z - scale(m) * ((3 - m) * v2 + (m - 2) * v3)) == 0
            if idx == -1:
                assert ll == d ** (m - 1) * (60 - 7 * m) / 120
                assert nll == m * d ** (m - 2) * (959 * m - 10785) / 5400
            out[str(k)] = {"LL": str(ll), "NLL": str(nll)}
        data[n] = out
    return dict(
        orders=list(orders),
        format="[a^k C_F (T_F n_f)^(k-1) z^n] Born-normalized dz spectrum, LL = L^(k-1), NLL = L^(k-2)",
        input_digest=digest(ref),
        by_n=data,
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--base", type=Path, default=RESULTS)
    ap.add_argument("--orders", type=int, nargs="+", default=[5, 6])
    ap.add_argument("--out", type=Path, default=RESULTS)
    cfg = ap.parse_args()
    report = compute(cfg.base, cfg.orders)
    target = (
        "highest_5_6.json.gz"
        if cfg.orders == [5, 6]
        else "highest_" + "_".join(map(str, cfg.orders)) + ".json.gz"
    )
    save_result(target, report, cfg.out)
    for key in ("-1", "0", "1"):
        print(key, report["by_n"][key])
