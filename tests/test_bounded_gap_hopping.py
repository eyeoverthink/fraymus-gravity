from unittest import TestCase

import numpy as np
from numpy.testing import assert_allclose, assert_array_equal

from examples.v46_reservoir import HOPPING, TEMPERATURE, WIDTHS, biased_reservoirs
from examples.v51_relaxed_ring import STIFFNESS
from examples.v53_live_geometry import ADVANCES, TIME, _spectrum, frozen_rates
from examples.v54_site_loss import _bounds, _loss
from fraymus.growth_front import deposition_history, grow_rings
from fraymus.live_growth import initialize_ring
from fraymus.reservoir_rates import canonical
from fraymus.ring_dynamics import bounded_gap_hopping, ring_matrix
from fraymus.site_loss import deletion_geometries, resolve_deletion


class BoundedGapHoppingTests(TestCase):
    def test_keeps_the_mean_and_bounds_close_pairs_in_single_and_batched_rings(self):
        geometry = np.array([[1e-18, 0.2, 0.3, 0.5], [0.01, 0.02, 0.02, 0.95], [0.25] * 4])
        couplings = bounded_gap_hopping(geometry, HOPPING)
        assert_allclose(couplings.mean(axis=1), HOPPING, rtol=0, atol=1e-16)
        self.assertTrue(np.all(couplings <= np.e * HOPPING))
        self.assertGreater(couplings[0, 0], couplings[0, -1])
        assert_array_equal(couplings[0], bounded_gap_hopping(geometry[0], HOPPING))
        assert_array_equal(couplings[2], np.full(4, HOPPING))
        for row in couplings:
            self.assertLessEqual(max(np.abs(np.linalg.eigvalsh(ring_matrix(-row)))), 2 * np.e * HOPPING)

    def test_rejects_invalid_gaps_instead_of_silently_altering_the_geometry(self):
        for gaps in ([0, 1], [-0.1, 1.1], [np.inf, 0.5]):
            with self.assertRaises(ValueError):
                bounded_gap_hopping(gaps, HOPPING)

    def test_site_bounds_enclose_exact_loss_under_the_bounded_spectrum(self):
        phases = deposition_history(12, ADVANCES[0])
        history = grow_rings(phases, TIME, STIFFNESS)
        source = initialize_ring(history, phases, 12)
        candidates = deletion_geometries(source, TIME, STIFFNESS)
        spectrum = _spectrum(source, False, bounded_gap_hopping)
        probability, _ = canonical(spectrum.energies, TEMPERATURE)
        for width in WIDTHS:
            baths = biased_reservoirs(width)
            limits = _bounds(source, spectrum, probability, candidates, baths, False, bounded_gap_hopping)
            for slot in range(12):
                parent = resolve_deletion(source, candidates, slot)
                parent_spec = _spectrum(parent, False, bounded_gap_hopping)
                exact = _loss(parent, source, parent_spec, spectrum, probability, baths, False) / 12
                self.assertGreater(exact, 0)
                self.assertLessEqual(exact, limits[slot] * (1 + 1e-12))

    def test_uniform_hopping_control_rates_are_identical(self):
        phases = deposition_history(12, ADVANCES[0])
        history = grow_rings(phases, TIME, STIFFNESS)
        sizes = np.arange(8, 13)
        self.assertEqual(frozen_rates(history, sizes, True),
                         frozen_rates(history, sizes, True, bond_law=bounded_gap_hopping))
