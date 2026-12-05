from unittest import TestCase

import numpy as np
from numpy.testing import assert_allclose, assert_array_equal

from examples.v46_reservoir import ALTERNATE, CENTERS, GEOMETRIES, GOLDEN
from examples.v50_elastic_ring import GOLDEN_LABEL, convergent_sizes, score_setting
from fraymus.ring_dynamics import ring_gaps, ring_hopping
from fraymus.ring_elasticity import chemical_potential_intervals, elastic_energy


class RingElasticityTests(TestCase):
    def test_spring_uses_scaled_neighbor_gaps_including_wrap(self):
        assert_allclose(ring_gaps(3, 0.2), [0.2, 0.2, 0.6])
        assert_allclose(ring_hopping(3, 0.2), [9 / 7, 9 / 7, 3 / 7])
        self.assertAlmostEqual(elastic_energy(3, 0.2, 2), 0.96)
        self.assertEqual(elastic_energy(3, 0.2, 0), 0)

    def test_uniform_springs_have_zero_strain_for_all_sizes(self):
        for size in (3, 49, 89, 377):
            self.assertEqual(elastic_energy(size, None, 0.4), 0)
            assert_array_equal(ring_hopping(size, None), np.ones(size))

    def test_stability_bounds_include_nonadjacent_competitors(self):
        sizes = np.array([32, 33, 34, 35, 36])
        # A strict minimum at 34 can lose to both endpoints for every mu.
        energies = np.array([0, 4, 1, 4, 0])
        bounds = chemical_potential_intervals(sizes, energies, 0.1)
        assert_allclose(bounds[2], [0.55, -0.55])
        assert_allclose(bounds[[0, -1]], [[-np.inf, -0.025], [0.025, np.inf]])

    def test_stability_bounds_predict_the_requested_margin(self):
        sizes, energies = np.array([3, 5, 6]), np.array([4, 1, 6])
        lower, upper = chemical_potential_intervals(sizes, energies, 1)[1]
        assert_allclose([lower, upper], [-1, 4])
        for mu in (lower, (lower + upper) / 2, upper):
            tilted = energies - mu * sizes
            self.assertGreaterEqual(min(tilted[0], tilted[2]) - tilted[1], 1)

    def test_convergent_controls_use_their_own_rotation(self):
        self.assertEqual(convergent_sizes(GOLDEN, 33, 419), [34, 55, 89, 144, 233, 377])
        self.assertEqual(convergent_sizes(ALTERNATE, 33, 419), [70, 169, 408])
        self.assertEqual(convergent_sizes(None, 33, 419), [])

    def test_joint_score_requires_the_matched_controls(self):
        rows = [{"geometry": label, "center": center, "width": 0.36, "passes": label == GOLDEN_LABEL}
                for label, *_ in GEOMETRIES for center in CENTERS]
        self.assertTrue(score_setting(rows, width=0.36)["passes"])
        with self.assertRaises(ValueError):
            score_setting(rows[:-1], width=0.36)
        for row in rows:
            if row["geometry"] == GEOMETRIES[1][0]:
                row["passes"] = True
        self.assertFalse(score_setting(rows, width=0.36)["passes"])
