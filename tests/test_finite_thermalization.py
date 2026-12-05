from unittest import TestCase
from unittest.mock import patch

import numpy as np
from numpy.testing import assert_allclose

from examples.v46_reservoir import GOLDEN, SITE_COST, TEMPERATURE, biased_reservoirs
from examples.v51_relaxed_ring import STIFFNESS, free_spectrum
from examples.v53_live_geometry import ADVANCES, TIME, _spectrum
from examples.v58_finite_thermalization import resolved_walk
from fraymus.growth_front import deposition_history, grow_rings
from fraymus.live_growth import initialize_ring
from fraymus.reservoir_rates import canonical, collective_insertion_link, collective_state_link, reservoir_rates, ring_spectrum
from fraymus.ring_dynamics import bounded_gap_hopping


class FiniteThermalizationTests(TestCase):
    def test_projected_resize_rates_match_full_matrix_for_real_and_complex_eigenstates(self):
        coordinates = np.sort(np.remainder(np.arange(8) * GOLDEN, 1))
        families = ((ring_spectrum(8, GOLDEN, 0.2), ring_spectrum(9, GOLDEN, 0.2)),
                    (free_spectrum(8), free_spectrum(9)))
        baths = biased_reservoirs(0.18)
        for lower, upper in families:
            full = collective_insertion_link(lower, upper, None, SITE_COST, winding=1, position=3,
                                             coordinates=coordinates)
            rates = reservoir_rates(full, baths)
            for growth, matrix in ((True, rates.growth), (False, rates.loss.T)):
                for source, expected in enumerate(matrix):
                    link = collective_state_link(lower, upper, SITE_COST, source, growth=growth, winding=1,
                                                 coordinates=coordinates, position=3)
                    selected = reservoir_rates(link, baths)
                    assert_allclose(selected.growth if growth else selected.loss, expected, rtol=1e-12, atol=1e-15)

    def test_reset_changes_energy_without_splitting_a_size_visit(self):
        class Draws:
            def __init__(self):
                self.steps = iter((0.1, 2.0))
                self.states = iter((0, 1))

            def exponential(self, scale):
                return next(self.steps)

            def random(self):
                return 0.999999

            def choice(self, count, p):
                return next(self.states)

        phases = deposition_history(10, ADVANCES[0])
        history = grow_rings(phases, TIME, STIFFNESS)
        initial = initialize_ring(history, phases, 10)
        spectrum = _spectrum(initial, False, bounded_gap_hopping)
        weights, _ = canonical(spectrum.energies, TEMPERATURE)
        with patch("examples.v58_finite_thermalization.HORIZON", 1):
            path = resolved_walk(initial, phases, None, ADVANCES[0], False, 0.36, Draws(),
                                 all_sites=True, reset_rate=1)
        self.assertEqual(path["resets"], 1)
        self.assertEqual(path["proposals"], 0)
        self.assertEqual(path["sizes"], [10])
        self.assertEqual(path["waits"], [1.0])
        self.assertAlmostEqual(path["late_excess_energy"], spectrum.energies[1] - weights @ spectrum.energies)
