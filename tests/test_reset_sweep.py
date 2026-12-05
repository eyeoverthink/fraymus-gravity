from unittest import TestCase
from unittest.mock import patch

import numpy as np
from numpy.testing import assert_allclose

from examples.v51_relaxed_ring import STIFFNESS
from examples.v53_live_geometry import ADVANCES, TIME
from examples.v58_finite_thermalization import resolved_walk
from examples.v59_reset_sweep import REPLICATES, cached_spectrum, reset_schedule, summarize
from fraymus.growth_front import deposition_history, grow_rings
from fraymus.live_growth import initialize_ring


class ResetSweepTests(TestCase):
    def test_scaled_reset_clocks_have_a_common_prefix_in_integrated_rate_units(self):
        slow = np.array(reset_schedule(0.0005, 3))
        fast = np.array(reset_schedule(0.001, 3))
        self.assertGreater(len(slow), 0)
        self.assertGreaterEqual(len(fast), len(slow))
        assert_allclose(slow, 2 * fast[:len(slow)], rtol=1e-15)
        self.assertEqual(reset_schedule(0, 3), ())

    def test_reset_clock_leaves_the_pending_resize_proposal_in_place(self):
        class ResizeDraws:
            def __init__(self):
                self.waits = iter((0.8, 0.8))
                self.uniform = iter((0.5, 1.0))

            def exponential(self, scale):
                return next(self.waits)

            def random(self):
                return next(self.uniform)

            def choice(self, count, p):
                return 0

        class ResetDraws:
            def choice(self, count, p):
                return 1

        phases = deposition_history(11, ADVANCES[0])
        history = grow_rings(phases, TIME, STIFFNESS)
        state = initialize_ring(history, phases, 10)
        with patch("examples.v58_finite_thermalization.HORIZON", 1):
            result = resolved_walk(state, phases, None, ADVANCES[0], False, 0.18, ResizeDraws(),
                                   all_sites=True, reset_rate=0.001, reset_events=(0.3,), reset_rng=ResetDraws())
        self.assertEqual(result["resets"], 1)
        self.assertEqual(result["proposals"], 1)
        self.assertEqual(result["sizes"], [10])
        self.assertEqual(result["waits"], [1.0])

    def test_cache_reuses_only_the_spectrum_of_an_identical_gap_vector(self):
        phases = deposition_history(12, ADVANCES[0])
        history = grow_rings(phases, TIME, STIFFNESS)
        first = initialize_ring(history, phases, 11)
        second = initialize_ring(history, phases, 12)
        solve = cached_spectrum(False)
        self.assertIs(solve(first), solve(first._replace(tick=first.tick + 1)))
        self.assertIsNot(solve(first), solve(second))

    def test_joint_bootstrap_uses_the_smaller_ratio_on_each_resample(self):
        path = {"sizes": [375, 376, 377, 378, 379], "waits": [5000, 100, 130, 110, 4660], "resets": 0}
        group = [{"replicate": i, "path": path} for i in range(REPLICATES)]
        draws = np.random.default_rng(9).integers(REPLICATES, size=(10, REPLICATES))
        summary, samples = summarize(group, draws)
        assert_allclose(samples, 130 / 110)
        assert_allclose(summary["joint_interval"], [130 / 110, 130 / 110])
