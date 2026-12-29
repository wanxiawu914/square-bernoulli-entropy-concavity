"""Fast regression checks for the arithmetic used in the certificates."""

import unittest
from fractions import Fraction as Q
from unittest.mock import patch

import numpy as np

from certificate import finite, low, outward, sparse
from checks import integer_points


class ArithmeticTests(unittest.TestCase):
    def test_sparse_rational_branches(self):
        # At 2046 the k=1 correction max(0, 2*l-r*r) switches to zero.
        # Plain integer zero divided by N would silently introduce a float.
        for j in (64, 2045, 2046, 2559):
            with self.subTest(cell=j):
                bound = sparse.cell_bound(j)
                self.assertIsInstance(bound, Q)
                self.assertGreater(bound, Q(1, 100))
        self.assertEqual(sparse.cell_bound(64) * 10**9 // 1, 44_938_205)
        for j in (63, 2560):
            with self.assertRaises(ArithmeticError):
                sparse.cell_bound(j)

    def test_signed_intervals(self):
        x = outward.interval(-2., 3.)
        y = outward.interval(-5., 1.)
        self.assertLessEqual((x * y).l, -15)
        self.assertGreaterEqual((x * y).h, 10)
        self.assertEqual((x**2).l, 0)
        self.assertGreaterEqual((x**2).h, 9)
        with self.assertRaises(ArithmeticError):
            _ = x / y
        with self.assertRaises(ValueError):
            _ = x**-1

    def test_subnormal_scaling(self):
        # Halving 1 and 3 units rounds in opposite directions at the bottom
        # of binary64. Inspect the enclosure before Taylor rounding hides it.
        tiny = 2.**-1074
        x = np.array([tiny, 3 * tiny])
        with np.errstate(under='ignore'), patch.object(
            outward, 'exp_small', wraps=outward.exp_small
        ) as series:
            result = outward.exp_pos(outward.I(x), 1)
        scaled = series.call_args.args[0]
        np.testing.assert_array_equal(scaled.l, [0., tiny])
        np.testing.assert_array_equal(scaled.h, [tiny, 2 * tiny])
        self.assertTrue(np.all((result.l <= 1) & (result.h > 1)))

    def test_log_table_range_and_units(self):
        lower, upper = low.lookup()
        for x in (2**21 - 1, 2**53):
            with self.assertRaises(ArithmeticError):
                low.logtab(np.array([x], dtype=float), lower)
        values = np.array([2**21, 2**51 - 1, 2**51, 2**53 - 1], dtype=float)
        lo, hi = low.logtab(values, lower), low.logtab(values, upper)
        log2_lo, log2_hi = integer_points.logint(2)
        for x, a, b in zip(values, lo, hi):
            l, h = integer_points.logint(int(x))
            self.assertLessEqual(int(a) * integer_points.S, low.L * (l - 51 * log2_hi))
            self.assertGreaterEqual(int(b) * integer_points.S, low.L * (h - 51 * log2_lo))
            self.assertLessEqual(b - a, 4)

    def test_finite_against_integer_counts(self):
        grid = np.array([1, 1024, 6448, 8192])
        with patch.object(finite, 'LIMIT', 9):
            values = finite.evaluate(grid)
        for n, row in enumerate(values, 1):
            for j, value in zip(grid, row):
                with self.subTest(n=n, numerator=j):
                    lo, hi = integer_points.raw(n, int(j), finite.DEN)
                    self.assertLess(hi - lo, Q('1e-16'))
                    self.assertLessEqual(abs(Q(float(value)) - lo), Q('1e-9'))
