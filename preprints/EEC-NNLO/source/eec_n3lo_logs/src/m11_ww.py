"""Section 126. Direct sign sums on one recoil arm and a double pole on the N arm."""

import argparse
from pathlib import Path

import mpmath as mp

from common import RESULTS, save_result
from same_arm import integral


def same_recoil(row, outer):
    a, h, b, lam, t1, t2 = map(mp.mpf, row[:6])
    mf, mg, shift = row[6:]
    delta = lam + b
    exps = {"f": mf + shift + lam, "g": mg - shift - 1 + b}
    inner = "g" if outer == "f" else "f"
    p, q = exps[inner], exps[outer]
    L = a + b + p + q
    gamma = 1 - L - h
    assert min(a, h, b, 1 + p, 1 + q, L, gamma, t1, t2 - t1) > 0
    cuts = [(0, t1, -1), (-1 / t1, -1 / t2, 0), (-1 / t2, 0, 0), (0, 1, 0), (0, 1, 1)]
    vals = [integral(lo, hi, t1, t2, a, L, p, q, b, branch) for lo, hi, branch in cuts]
    signs = [(-1, 1, -1, -1), (-1, 1, 1, -1), (-1, 1, 1, 1), (1, 1, 1, 1), (1, -1, 1, 1)]
    i, pi = mp.j, mp.pi
    checks = []
    for sigma in (1, -1):
        terms = {}
        for val, (sx, st, s1, s2) in zip(vals, signs):
            for sv in (1, -1):
                d = sv * st
                if d == sigma:
                    pieces = [(-d, mp.beta(L, h)), (d, mp.beta(gamma, h))]
                else:
                    pieces = [(d, mp.beta(L, gamma))]
                for sy, radial in pieces:
                    w = {inner: s1 * sv, outer: s2 * sv}
                    tau, rho = -w["f"], -w["g"]
                    code = (sv, sx * sv, sy, tau, rho)
                    phase = (1 - a) * sx * sv + (1 - h) * sy + (1 - b) * sv + b * (rho - tau)
                    coeff = -tau**mf * rho ** (mg + 1) * (tau * rho) ** shift * mp.exp(i * pi * phase / 2)
                    terms[code] = terms.get(code, 0) + val * radial * coeff
        assert len(terms) == 13
        direct = sum(terms.values())
        predicted = (
            4 * (-i) ** (mf + mg - 1) * mp.exp(-i * pi * sigma * gamma / 2)
            * mp.gamma(L) * mp.gamma(gamma) / mp.gamma(1 - h)
            * mp.sinpi(delta / 2)
            * (mp.sinpi(a) * vals[2] + (outer == "g") * (-1) ** (mg - shift - 1) * mp.sinpi(a + b) * vals[1])
        )
        error = abs(direct - predicted) / max(mp.mpf(1), abs(direct), abs(predicted))
        assert error < mp.mpf("1e-35"), (row, outer, sigma, error)
        assert (abs(direct) < mp.mpf("1e-35")) if delta == 0 else (abs(direct) > mp.mpf("1e-4"))
        checks.append(dict(sigma=sigma, magnitude=mp.nstr(abs(direct), 16) if delta else "<1e-35"))
    return dict(input=row, outer=outer, cells=13, special=bool(delta == 0), checks=checks)


def double_pole(b):
    B = mp.beta(1, b) * mp.beta(1, 1 + 4 * b)
    radial = mp.gamma(2 + 3 * b) * mp.gamma(1 + b) * mp.gamma(-6 * b) * mp.gamma(3 + 8 * b)
    radial *= mp.beta(1 + 6 * b, 1 + 6 * b)
    phase = -2 * mp.pi * mp.exp(mp.j * mp.pi * (3 * b - 2) / 2) * (-mp.expm1(4 * mp.j * mp.pi * b))
    angular = B * phase * mp.gamma(1 + 5 * b) * mp.gamma(-7 * b) / mp.gamma(1 - b) ** 2
    return -radial * angular / 2


def compute():
    rows = [
        ["0.25", "0.14", "0.40", "0.23", "0.6", "2.25", 0, 0, 0],
        ["0.24", "0.12", "0.19", "-0.12", "1.3", "1.8", 0, 1, 0],
        ["0.24", "0.14", "0.22", "-0.22", "0.21", "4.1", 1, 0, 0],
        ["0.34", "0.18", "0.25", "-0.25", "0.5", "3.5", 0, 1, 0],
        ["0.15", "0.12", "0.23", "-0.11", "0.47", "2.4", 0, 1, 1],
    ]
    with mp.workdps(60):
        aa = [same_recoil(row, outer) for row in rows for outer in ("f", "g")]
        nn = []
        for e in (5, 12, 24):
            b = mp.mpf(10) ** -e
            ratio = b**2 * double_pole(b) / (4 * mp.j * mp.pi**2 / 21)
            assert abs(ratio - 1) < 100 * b
            nn.append(dict(b=f"1e-{e}", scaled_over_limit=mp.nstr(ratio, 29)))
        return dict(aa=aa, aa_parameters=["alpha", "beta", "b", "lambda", "t1", "t2", "mf", "mg", "shift"],
                    aa_scaled_error_below="1e-35", nn=nn, nn_limit="4 i pi^2 / 21")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, default=RESULTS)
    result = compute()
    save_result("m11_ww.json", result, ap.parse_args().out)
    print(len(result["aa"]) * 2, "AA checks,", len(result["nn"]), "NN checks")
