"""Highest-flavour EEC at fixed z^n and order a^k (section 71).

Query: python -B src/coefficients.py --n 0 --k 5 --digits 40
Rebuild the comparison and sample records: python -B src/coefficients.py --out results
"""

import argparse
import hashlib
import json
from functools import lru_cache
from math import factorial
from pathlib import Path

import sympy as sp

from common import RESULTS, ROOT, digest, flint_imports, read_result, save_result
from flavour_constants import constants, reduce_weight_five
from mixed_moments import row


CONVENTION = "Born-normalized dz, a=alpha_s(Q)/(2*pi), [a^k C_F (T_F n_f)^(k-1) z^n], L=log(z)"


def _validate(n, k, digits=None):
    if type(n) is not int or n < -1:
        raise ValueError("n must be an integer >= -1")
    if type(k) is not int or k < 1:
        raise ValueError("k must be a positive integer")
    if digits is not None and (type(digits) is not int or digits < 1):
        raise ValueError("digits must be a positive integer")


def _tower(n, k, logs_only):
    """Compute through order k once, including all lower orders for checks."""
    _validate(n, k)
    logs = row(n, k)[-1] if k >= 2 else {}
    c = None if logs_only else constants(n, k)
    result = {}
    for order in range(1, k + 1):
        part = {} if c is None else {0: c[order - 1]}
        for j in range(1, order):
            part[j] = reduce_weight_five(logs[f"a{order}_L{j}"])
        result[order] = part
    return result


def exact_coefficients(n, k, *, logs_only=False):
    """Return {j: SymPy coefficient of L^j} at order k only."""
    return _tower(n, k, logs_only)[k]


def _binary(index):
    if not index or index[0] < 2 or min(index) < 1:
        raise ValueError(f"expected a convergent multiple zeta index, got {index}")
    return "".join("0" * (a - 1) + "1" for a in index)


def _index(bits):
    if not bits:
        return ()
    assert bits.endswith("1")
    return tuple(1 + len(block) for block in bits[:-1].split("1"))


def _splits(index):
    """The path 0 -> 1/2 -> 1, with the upper part reversed and complemented."""
    w = _binary(index)
    swap = str.maketrans("01", "10")
    return tuple(
        (_index(w[:i][::-1].translate(swap)), _index(w[i:])) for i in range(len(w) + 1)
    )


def _mzv_balls(indices, arb, terms):
    """Evaluate all requested MZVs in the current Arb context, sharing tails."""
    splits = {index: _splits(index) for index in indices}
    words = {word for pairs in splits.values() for pair in pairs for word in pair if word}
    tails = {word[j:] for word in words for j in range(len(word))}
    # For H_m(a,v), read H_{m-1}(v) before it changes. Strict order matters.
    order = sorted(tails, key=lambda w: (-len(w), w))
    powers = sorted({w[0] for w in tails})
    H = {w: arb(0) for w in tails}
    H[()] = arb(1)
    li = {w: arb(0) for w in words}
    li[()] = arb(1)
    for m in range(1, terms + 1):
        inv = {a: arb(1) / (m**a) for a in powers}
        scale = arb((1, -m))
        for w in order:
            delta = H[w[1:]] * inv[w[0]]
            if w in words:
                li[w] += scale * delta
            H[w] += delta
    # H_{m-1}(v) <= prod_{j<m}(1+1/j) = m. The omitted positive sum
    # of every nonempty Li is bounded by sum_{m>N} 2^-m = 2^-N.
    half = (1, -terms - 1)
    tail = arb(half, half)
    for w in words:
        li[w] += tail
    return {
        index: sum((li[u] * li[v] for u, v in pairs), arb(0))
        for index, pairs in splits.items()
    }


def _eval_balls(expressions, arb, terms):
    symbols = set().union(*(x.free_symbols for x in expressions.values()))
    indices = {}
    for symbol in symbols:
        if not symbol.name.startswith("Z_"):
            raise ValueError(f"unknown constant {symbol}")
        indices[symbol] = tuple(map(int, symbol.name[2:].split("_")))
    z = _mzv_balls(indices.values(), arb, terms) if indices else {}

    @lru_cache(None)
    def evaluate(x):
        if x.is_Rational:
            return arb(int(x.p)) / int(x.q)
        if x == sp.pi:
            return arb.pi()
        if x.is_Symbol:
            return z[indices[x]]
        if x.func == sp.zeta and len(x.args) == 1 and x.args[0].is_Integer and x.args[0] > 1:
            return arb(int(x.args[0])).zeta()
        if x.is_Pow and x.exp.is_Integer:
            return evaluate(x.base) ** int(x.exp)
        if x.is_Add:
            return sum(map(evaluate, x.args), arb(0))
        if x.is_Mul:
            value = arb(1)
            for arg in x.args:
                value *= evaluate(arg)
            return value
        raise ValueError(f"unsupported exact expression {x}")

    return {key: evaluate(x) for key, x in expressions.items()}, len(z)


def _fixed(ball, scale, digits):
    """Pick an integer p, then verify the whole interval lies in |scale*x-p| < 1."""
    scaled = scale * ball
    if not scaled.is_finite():
        raise ArithmeticError("nonfinite coefficient interval")
    p = (scaled.mid() + 0.5).floor().unique_fmpz()
    if p is None or not abs(scaled - p) < 1:
        return None
    text = str(abs(p)).zfill(digits + 1)
    return ("-" if p < 0 else "") + text[:-digits] + "." + text[-digits:]


def _decimals(expressions, digits):
    flint = flint_imports()
    scale = 10**digits
    bits = scale.bit_length() + 64
    while True:
        with flint.ctx.workprec(bits):
            terms = bits + 8
            values, count = _eval_balls(expressions, flint.arb, terms)
            decimal = {key: _fixed(x, scale, digits) for key, x in values.items()}
        if all(v is not None for v in decimal.values()):
            return decimal, dict(
                decimal_places=digits,
                absolute_error_lt=f"1e-{digits}",
                working_bits=bits,
                mzv_count=count,
                terms_per_half_polylog=terms if count else 0,
                half_polylog_tail_le=f"2^-{terms}" if count else None,
            )
        bits *= 2


def coefficients(n, k, *, logs_only=False, digits=None):
    """Return a JSON-compatible result for one n,k. Digits counts decimal places."""
    _validate(n, k, digits)
    part = exact_coefficients(n, k, logs_only=logs_only)
    values = {f"L{j}": value for j, value in part.items()}
    result = dict(
        convention=CONVENTION,
        n=n,
        k=k,
        logs_only=logs_only,
        exact={key: str(x) for key, x in values.items()},
    )
    if digits is not None:
        result["decimal"], result["numeric"] = _decimals(values, digits)
    return result


def _check_special_values():
    """Compare the split sums with independent Arb zeta, product and sum formulas."""
    flint = flint_imports()
    arb = flint.arb
    bits, terms = 256, 280
    with flint.ctx.workprec(bits):
        z = {w: arb(w).zeta() for w in range(2, 9)}
        targets = {(w,): z[w] for w in range(2, 9)}
        targets.update({(2,) + (1,) * (w - 2): z[w] for w in range(3, 9)})
        targets.update({(2,) * r: arb.pi() ** (2 * r) / factorial(2 * r + 1) for r in (2, 3, 4)})
        targets[(3, 3)] = (z[3] ** 2 - z[6]) / 2
        targets[(3, 2)] = 3 * z[2] * z[3] - 11 * z[5] / 2
        targets[(2, 3)] = 9 * z[5] / 2 - 2 * z[2] * z[3]
        doubles = {w: [(i, w - i) for i in range(2, w)] for w in range(3, 9)}
        indices = set(targets).union(*doubles.values())
        mzv = _mzv_balls(indices, arb, terms)
        errors = {str(index): mzv[index] - value for index, value in targets.items()}
        for w, words in doubles.items():
            errors[f"weight_{w}_depth_2_sum"] = sum(mzv[key] for key in words) - z[w]
        for name, diff in errors.items():
            assert diff.contains(0) and abs(diff) < arb("1e-65"), (name, diff)
    return dict(
        working_bits=bits, terms_per_half_polylog=terms,
        differences_contain_zero_and_abs_lt="1e-65", identities=sorted(errors),
    )


def compute():
    """Generate the fixed sample and compare all nine NNLO entries with the archive."""
    rows = {n: _tower(n, 6, False) for n in (-1, 0, 1)}
    path = ROOT / "evidence" / "v20ffcol.json"
    sha = hashlib.sha256(path.read_bytes()).hexdigest()
    assert sha == "dc82fad082392043675dd9c2a86691a7f602f128ccce271a7c649afa47f52c83"
    archived = read_result(path.name, path.parent)["coefficients"]
    checks = {}
    values = {}
    for n, tower in rows.items():
        diff = [sp.expand(tower[3][j] - sp.sympify(archived[str(n)][j])) for j in range(3)]
        assert diff == [0, 0, 0], (n, diff)
        checks[str(n)] = list(map(str, diff))
        for k in range(3, 7):
            assert set(tower[k]) == set(range(k))
            for j, x in tower[k].items():
                values[n, k, j] = x
    decimals, numeric = _decimals(values, 50)
    samples = {}
    for n in rows:
        samples[str(n)] = {}
        for k in range(3, 7):
            samples[str(n)][str(k)] = dict(
                exact={f"L{j}": str(values[n, k, j]) for j in range(k)},
                decimal={f"L{j}": decimals[n, k, j] for j in range(k)},
            )
    return dict(
        convention=CONVENTION,
        indexing="coefficients[n][k][exact or decimal][Lj]",
        numeric=numeric,
        checks=dict(
            nnlo_sha256=sha,
            nnlo_differences_L0_L1_L2=checks,
            independent_mzv_checks=_check_special_values(),
            coefficients_digest=digest(samples),
        ),
        coefficients=samples,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--n", type=int, help="angular power, n >= -1")
    parser.add_argument("--k", type=int, help="perturbative order, k >= 1")
    parser.add_argument("--logs-only", action="store_true", help="skip L^0 and its computation")
    parser.add_argument("--digits", type=int, help="also certify decimal places, with absolute error < 10^-digits")
    parser.add_argument("--out", type=Path, help="rebuild the fixed sample coefficients.json in this directory")
    args = parser.parse_args()
    if args.n is None and args.k is None:
        if args.logs_only or args.digits is not None:
            parser.error("--logs-only and --digits need both --n and --k")
        report = compute()
        save_result("coefficients.json", report, args.out or RESULTS)
        print(json.dumps(report["checks"], indent=2))
        return
    if args.n is None or args.k is None:
        parser.error("--n and --k must be specified together")
    if args.out is not None:
        parser.error("--out is for rebuilding the fixed sample. Use stdout for individual queries")
    try:
        _validate(args.n, args.k, args.digits)
    except ValueError as exc:
        parser.error(str(exc))
    result = coefficients(args.n, args.k, logs_only=args.logs_only, digits=args.digits)
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
