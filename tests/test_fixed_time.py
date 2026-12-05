from unittest import TestCase

import numpy as np
from numpy.testing import assert_allclose, assert_array_equal

from examples.v46_reservoir import TEMPERATURE, biased_reservoirs
from examples.v51_relaxed_ring import STIFFNESS
from examples.v53_live_geometry import ADVANCES, TIME, _spectrum
from examples.v54_site_loss import _growth, _loss, trajectory
from examples.v55_fixed_time import observe_window
from examples.v55_trap_trace import decompose_link
from fraymus.growth_front import deposition_history, grow_rings
from fraymus.live_growth import initialize_ring
from fraymus.reservoir_rates import canonical
from fraymus.site_loss import thin_jump


class FixedTimeTests(TestCase):
    def test_thinning_skips_a_proposal_beyond_the_time_boundary(self):
        class Retry:
            def random(self, size=None):
                return 0.99 if size is None else np.array([0.5, 0.0])

        evaluated = []

        def actual_rate(slot):
            evaluated.append(slot)
            return 0.05

        elapsed, slot, trials = thin_jump(0.2, np.array([0.1, 0.4]), (0.25, 0.6), Retry(), actual_rate,
                                          stop_after=0.5)
        self.assertEqual((elapsed, slot, trials), (0.5, None, 1))
        self.assertEqual(evaluated, [1])

    def test_frozen_path_stays_at_last_size_when_wait_is_censored(self):
        phases = np.arange(4) / 4
        history = grow_rings(phases, TIME, STIFFNESS)
        initial = initialize_ring(history, phases, 3)
        frozen = {3: (1.0, 0.0), 4: (0.0, 1.0)}
        path = trajectory(initial, phases, None, ADVANCES[0], False, frozen, 0.18,
                          [(0.1, 0.2), (0.8, 0.3)], np.random.default_rng(42), method="frozen", horizon=0.5)
        self.assertEqual(path["sizes"], [3, 4])
        self.assertEqual(path["final_size"], 4)
        self.assertTrue(path["censored"])
        self.assertAlmostEqual(sum(path["waits"]), 0.5)

    def test_window_clips_occupancy_and_counts_restricted_dwells_per_visit(self):
        path = {"sizes": [377, 376, 377, 376, 377, 378], "waits": [2, 2, 1, 1, 1, 3]}
        share, total, counts = observe_window(path, 2, 10, 2)
        assert_allclose(share, np.array([3, 2, 3]) / 8)
        assert_allclose(total, [3, 2, 2])
        assert_array_equal(counts, [2, 2, 1])

    def test_trap_decomposition_matches_the_actual_bath_rate(self):
        phases = deposition_history(12, ADVANCES[0])
        history = grow_rings(phases, TIME, STIFFNESS)
        lower = initialize_ring(history, phases, 11)
        upper = initialize_ring(history, phases, 12)
        low, high = _spectrum(lower, False), _spectrum(upper, False)
        slot = upper.ring.insertion
        baths = biased_reservoirs(0.36)
        growth_pop, _ = canonical(low.energies, TEMPERATURE)
        loss_pop, _ = canonical(high.energies, TEMPERATURE)
        growth = decompose_link(lower, upper, low, high, slot, growth_pop, baths, growth=True)
        loss = decompose_link(lower, upper, low, high, slot, loss_pop, baths, growth=False)
        assert_allclose(growth[0], _growth(lower, upper, low, high, growth_pop, baths, False), rtol=1e-13)
        parent = lower._replace(ring=lower.ring._replace(insertion=slot))
        assert_allclose(loss[0], _loss(parent, upper, low, high, loss_pop, baths, False), rtol=1e-13)
        self.assertGreater(growth[4], growth[0])
        self.assertGreater(loss[4], loss[0])
