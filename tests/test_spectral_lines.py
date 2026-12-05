from unittest import TestCase

import numpy as np
from numpy.testing import assert_allclose, assert_array_equal

from examples.v46_reservoir import CENTERS, GEOMETRIES, WIDTHS, biased_reservoirs
from examples.v49_linewidth import (
    DETUNINGS, NARROW_WIDTHS, _scaled_edges, bath_pair, interior_peaks, operating_points,
    score_conditions,
)
from fraymus.reservoir_rates import Link, Rates, Reservoir, energy_steady_state
from fraymus.spectral_lines import band_diagnostics, group_lines


class SpectralLineTests(TestCase):
    def test_grouping_merges_coincident_frequencies_and_ignores_zero_overlap(self):
        link = Link(np.array([[1.0, 1.0 + 4e-13, 1.5, 2.0]]),
                    np.array([[0.3, 0.4, 0, 0.2]]))
        grouped = group_lines(link)
        assert_array_equal(grouped.energies, [1.0, 2.0])
        assert_array_equal(grouped.ordered_pairs, [0, 1, 3])
        assert_array_equal(grouped.starts, [0, 2])

    def test_isolated_resonance_dominates_in_narrow_band(self):
        link = Link(np.array([[0.8, 1.0], [1.0, 1.2]]), np.array([[0.2, 0.6], [0.6, 0.2]]))
        bath = Reservoir(0.25, 1.0, 1.0, 0.001, 0.5)
        uniform = np.array([0.5, 0.5])
        result = band_diagnostics(link, group_lines(link), bath, uniform, uniform)
        expected = 0.25 * np.sum(link.overlap_squared / (1 + ((link.energies - 1) / 0.001)**2))
        self.assertAlmostEqual(result["combined_rate"], expected)
        self.assertEqual(result["lines_inside_half_width"], 1)
        self.assertAlmostEqual(result["dominant_line_spacing"], 0.2)
        self.assertGreater(result["rate_fraction_inside_half_width"], 0.999)
        self.assertTrue(result["dominant_resolved_line"])

    def test_a_tail_dominated_band_is_not_a_resolved_resonance(self):
        link = Link(np.array([[1.0, 1.5]]), np.array([[0.9, 0.1]]))
        bath = Reservoir(0.25, 1.0, 1.02, 0.001)
        result = band_diagnostics(link, group_lines(link), bath, np.array([1.0]), np.array([0.5, 0.5]))
        self.assertEqual(result["lines_inside_half_width"], 0)
        self.assertEqual(result["rate_fraction_inside_half_width"], 0)
        self.assertGreater(result["dominant_line_fraction"], 0.99)
        self.assertFalse(result["dominant_resolved_line"])

    def test_nearby_second_line_prevents_resolution_of_a_strong_line(self):
        link = Link(np.array([[1.0, 1.0015]]), np.array([[0.98, 0.02]]))
        bath = Reservoir(0.25, 1.0, 1.0, 0.001)
        result = band_diagnostics(link, group_lines(link), bath, np.array([1.0]), np.array([0.5, 0.5]))
        self.assertGreater(result["dominant_line_fraction"], 0.98)
        self.assertEqual(result["lines_inside_half_width"], 1)
        self.assertAlmostEqual(result["dominant_line_spacing"], 0.0015)
        self.assertFalse(result["dominant_resolved_line"])


class LinewidthSweepTests(TestCase):
    def test_widths_and_offsets_are_fixed_across_sizes(self):
        self.assertEqual(operating_points(0), operating_points(2))
        self.assertEqual({width for width, offset in operating_points(1) if offset == 0},
                         set(WIDTHS + NARROW_WIDTHS))
        self.assertEqual({offset for _, offset in operating_points(1)} - {0}, set(DETUNINGS))
        reference = biased_reservoirs(NARROW_WIDTHS[-1])
        for offset in DETUNINGS:
            shifted = bath_pair(NARROW_WIDTHS[-1], offset)
            self.assertEqual(shifted, tuple(bath._replace(center=bath.center + offset) for bath in reference))

    def test_rate_scaling_keeps_populations_and_restores_dwell_units(self):
        edges = [Rates(np.array([[2e-12]]), np.array([[1e-12]]))]
        scaled, factor = _scaled_edges(edges)
        state = energy_steady_state(scaled)
        assert_allclose(state.occupancy, [1 / 3, 2 / 3])
        assert_allclose(state.dwell / factor, [5e11, 1e12])

    def test_selection_requires_three_joint_peaks_and_specificity_at_one_point(self):
        rows = [{"center": center, "geometry": label, "winding": 1, "width": 0.0018,
                 "offset": 0.0, "other_peaks": [center + 2], "passes": label == GEOMETRIES[0][0]}
                for center in CENTERS for label, *_ in GEOMETRIES]
        self.assertTrue(score_conditions(rows)[0]["passes"])
        self.assertEqual(score_conditions(rows)[0]["other_golden_peaks"], 3)
        self.assertIsNone(score_conditions(rows[:-1])[0]["passes"])
        for row in rows:
            if row["geometry"] == GEOMETRIES[1][0]:
                row["passes"] = True
        self.assertFalse(score_conditions(rows)[0]["passes"])
        assert_allclose(interior_peaks(np.array([1, 1.1, 1, 1.1, 1]),
                                      np.array([1, 1.1, 1, 1.0, 1])), [1])
