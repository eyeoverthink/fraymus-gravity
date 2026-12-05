from math import log
from unittest import TestCase

import numpy as np
from numpy.testing import assert_allclose, assert_array_equal

from examples.v42_pagecurve import page_curve
from fraymus.entropy import fibonacci, vacuum_channels, vacuum_entropies, vacuum_entropy
from fraymus.model import PHI


class VacuumEntropyTests(TestCase):
    def test_exact_counts_include_the_vacuum_and_exclude_a_single_anyon(self):
        self.assertEqual([vacuum_channels(count) for count in range(8)],
                         [1, 0, 1, 1, 2, 3, 5, 8])
        self.assertEqual(vacuum_entropy(2), 0.0)
        self.assertEqual(vacuum_entropy(3), 0.0)
        self.assertAlmostEqual(vacuum_entropy(5), log(3))
        with self.assertRaises(ValueError):
            vacuum_entropy(1)

    def test_big_counts_are_not_cast_to_float_before_taking_the_log(self):
        self.assertEqual(fibonacci(100), 354224848179261915075)
        count = vacuum_channels(6765)
        self.assertGreater(count.bit_length(), 1024)
        self.assertAlmostEqual(vacuum_entropy(6765), log(count))

    def test_bulk_entropy_matches_individual_counts_and_binet_intercept(self):
        assert_allclose(list(vacuum_entropies(35)), [vacuum_entropy(count) for count in range(2, 35)])
        self.assertAlmostEqual(vacuum_entropy(100) - 100 * log(PHI), -log(PHI + 2), places=12)


class PageCurveTests(TestCase):
    def test_exact_finite_budget_has_a_split_peak_and_zero_remnant(self):
        rungs, cells, remaining, envelope = page_curve(top_rung=8)
        assert_array_equal(rungs, [8, 7, 6, 5, 4, 3])
        assert_array_equal(cells, [21, 13, 8, 5, 3, 2])
        assert_allclose(remaining, np.log([6765, 144, 13, 3, 1, 1]))
        self.assertAlmostEqual(envelope[1], log(6765) - log(144))
        self.assertAlmostEqual(envelope[2], log(13))
        self.assertGreater(envelope[1], envelope[2])
        self.assertEqual(remaining[-1], 0.0)
        self.assertEqual(envelope[-1], 0.0)
        self.assertTrue(np.all(envelope >= 0.0))
        self.assertAlmostEqual(float((-np.diff(remaining)).sum()), remaining[0])

    def test_two_large_rung_ratios_converge_without_becoming_equal(self):
        _, _, remaining, envelope = page_curve()
        assert_allclose(envelope[1:3] / remaining[0], [0.382116943, 0.381721772], atol=5e-10)
        self.assertAlmostEqual(envelope[1] - envelope[2], log(PHI + 2), places=10)
