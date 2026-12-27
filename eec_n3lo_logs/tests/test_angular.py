"""Small exact tests. No graph search, compiled project binary or writes to results."""

import hashlib
from math import prod
from fractions import Fraction as Q
from pathlib import Path
import sys
import unittest

import sympy as sp

BASE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(BASE / "src"))
import closure
import coefficients
from common import read_result
import cuts


class TestAngularMoments(unittest.TestCase):
    def test_high_poles_must_cancel(self):
        for k in range(1, 10):
            nodes = list(range(1, k + 1))
            mat = sp.Matrix([[t**j for t in nodes] for j in range(k)])
            self.assertNotEqual(mat.det(), 0)
            top = [(-1) ** (k - t) * sp.binomial(k - 1, t - 1) for t in nodes]
            self.assertEqual(list(mat * sp.Matrix(top)), [0] * (k - 1) + [sp.factorial(k - 1)])

    def test_order_five_requires_an_extra_input(self):
        d = closure.example()
        self.assertEqual(d["moments"][5], "1/120")
        self.assertEqual(d["zero_at_six"][4], "1/24")
        self.assertEqual(Q(d["divisor_at_zero"], 120), 21)
        self.assertEqual(Q(prod(8 - i for i in range(1, 5)), 24), 35)

    def test_collision_uses_derivatives(self):
        s, x = sp.symbols("s x")
        split = 1 / x * (1 / (s + x) - 1 / (s + 2 * x))
        self.assertEqual(sp.limit(split, x, 0), s**-2)
        self.assertEqual(sp.residue(split, s, -x) + sp.residue(split, s, -2 * x), 0)
        self.assertEqual(sp.residue(s * split, s, -x) + sp.residue(s * split, s, -2 * x), 1)

    def test_seven_cut_phases(self):
        q = cuts.algebra()
        self.assertEqual(len(q["terms"]), 7)
        self.assertEqual(q["sum"], "0")
        self.assertEqual(q, read_result("cut_check.json")["analytic"])

    def test_user_example(self):
        blob = (BASE / "evidence" / "EEC-cut-checks.zip").read_bytes()
        d = read_result("side_join.json")
        self.assertEqual(hashlib.sha256(blob).hexdigest(), d["archive"])
        self.assertEqual((d["cuts"], d["rays"], d["exceptional"]), (12, 53, 7))
        rows = [v for v in d["rows"] if "finite_L" in v]
        self.assertEqual(len(rows), 7)
        for j in range(6):
            self.assertEqual(sp.expand(sum(sp.sympify(v["finite_L"][j]) for v in rows)), 0)
        self.assertTrue(any(sp.sympify(v["finite_L"][5]) == sp.Rational(125, 54) for v in rows))


class TestSixthOrder(unittest.TestCase):
    def test_ordinary_sixth_order_moments(self):
        # A monic polynomial may replace m**p only modulo the lower moments.
        expected = {
            6: [7, 28, 84, 210],
            7: [-3, -8, -12, 0],
            8: [Q(3, 4), 1, 0, 0],
            9: [Q(-1, 12), 0, 0, 0],
        }
        for p, row in expected.items():
            roots = list(range(1, 7)) + [11, 10, 9][: p - 6]
            factor = prod(range(1, p + 1))
            self.assertEqual([Q(prod(m - r for r in roots), factor) for m in range(8, 12)], row)

    def test_special_sixth_order_projection(self):
        # Use the SAME shift -2 for both remaining nodes. The original
        # slope 11 and the shifted slope 9 have different projection factors.
        x, b, t, v, w = sp.symbols("x b t v w")
        pi = lambda m: prod((m - r) * b for r in range(1, 7))
        self.assertEqual(pi(8), 5040 * b**6)
        self.assertEqual(pi(9), 20160 * b**6)
        self.assertEqual(pi(11) / sp.factorial(6), 210 * b**6)
        y = {8: 0, 9: 0, 10: pi(8) * t / b**5, 11: pi(9) * (v / b**6 + w / b**5)}
        poly = sp.expand(sum(y[m] * prod(x - r * b for r in y if r != m) for m in y))
        factored = (x - 8 * b) * (x - 9 * b) * ((y[10] + y[11]) * x - b * (11 * y[10] + 10 * y[11]))
        self.assertEqual(sp.expand(poly - factored), 0)
        self.assertEqual(poly.subs(b, 0) / sp.factorial(6), 28 * v * x**3)

    def test_two_counts_of_12960_have_different_origins(self):
        cuts = read_result("m11_routes.json.gz")
        oriented = read_result("m11_insertion_ward.json")["oriented"]
        shapes = list(cuts["by_style"].values())
        self.assertEqual(sum(row[0] for row in shapes), len(cuts["ids"]))
        self.assertEqual(sum(row[2] for row in shapes), 1361070)
        self.assertEqual(len(cuts["ids"]) - dict(cuts["highest"])[8], 12960)
        self.assertEqual(oriented["grouped"], sum(oriented["channels"].values()))
        self.assertEqual(oriented["grouped"], 270 * 3 * 16)
        self.assertEqual(oriented["before_WN_sum"] - oriented["grouped"], oriented["channels"]["WN"])


class TestHighestFlavour(unittest.TestCase):
    def test_leading_power(self):
        for k in (2, 3, 4, 5, 6, 7):
            logs = coefficients.exact_coefficients(-1, k, logs_only=True)
            self.assertEqual(set(logs), set(range(1, k)))
            self.assertEqual(
                sp.expand(logs[k - 1]), sp.Rational(2, 3) ** (k - 2) * (60 - 7 * (k - 1)) / 120
            )

    def test_regular_power_and_normalization(self):
        logs = coefficients.exact_coefficients(0, 4, logs_only=True)
        self.assertEqual(sp.expand(logs[3] + 16 * sp.pi**2 / 27), sp.Rational(85847, 14175))
        lp = coefficients.exact_coefficients(-1, 4, logs_only=True)
        self.assertEqual(sp.expand(lp[1] - 34 * sp.pi**2 / 135), sp.Rational(177899, 10125))
        self.assertEqual(lp[2], -sp.Rational(659, 225))

    def test_constants_and_empty_column(self):
        self.assertEqual(coefficients.exact_coefficients(-1, 1, logs_only=True), {})
        self.assertEqual(coefficients.exact_coefficients(-1, 1)[0], sp.Rational(3, 4))
        sample = read_result("coefficients.json")["coefficients"]["0"]["3"]["exact"]
        values = coefficients.exact_coefficients(0, 3)
        self.assertEqual({f"L{j}": str(w) for j, w in values.items()}, sample)

    def test_invalid_orders(self):
        for n, k, d in ((-2, 2, None), (0, 0, None), (0, 1, 0), (False, 1, None)):
            with self.assertRaises(ValueError):
                coefficients.coefficients(n, k, digits=d)


if __name__ == "__main__":
    unittest.main()
