from unittest import TestCase
from unittest.mock import patch

import numpy as np

from examples.v46_reservoir import CENTERS
from examples.v51_relaxed_ring import STIFFNESS
from examples.v53_live_geometry import ADVANCES, TIME
from examples.v58_finite_thermalization import resolved_walk
from examples.v60_wide_windows import RADIUS, REPLICATES, START_OFFSET, _confirmed_lower, start_for_seed, summarize_window
from fraymus.growth_front import deposition_history, grow_rings
from fraymus.live_growth import initialize_ring


class WideWindowTests(TestCase):
    def test_fixed_offsets_give_equal_starts_at_each_center(self):
        for center in CENTERS:
            starts = [start_for_seed(center, seed) for seed in range(REPLICATES)]
            self.assertEqual(starts, [center - START_OFFSET] * (REPLICATES // 2)
                             + [center + START_OFFSET] * (REPLICATES // 2))
            self.assertTrue(all(center - RADIUS < size < center + RADIUS for size in starts))

    def test_explicit_window_reflects_at_its_own_boundaries(self):
        class Draws:
            def __init__(self):
                self.waits = iter((0.1, 0.1, 0.5))

            def exponential(self, scale):
                return next(self.waits)

            def random(self):
                return 0.0

            def choice(self, count, p):
                return 0

        phases = deposition_history(11, ADVANCES[0])
        history = grow_rings(phases, TIME, STIFFNESS)
        initial = initialize_ring(history, phases, 10)
        with patch("examples.v58_finite_thermalization.HORIZON", 0.3):
            row = resolved_walk(initial, phases, None, ADVANCES[0], False, 0.18, Draws(),
                                all_sites=False, reset_rate=0, window=(10, 11))
        self.assertEqual(row["sizes"], [10, 11, 10])
        self.assertEqual(row["proposals"], 2)
        self.assertTrue(row["censored"])

    def test_off_target_peaks_and_unreached_target_are_recorded_separately(self):
        center = 89
        rows = []
        for seed in range(REPLICATES):
            start = start_for_seed(center, seed)
            path = {"sizes": [start, center + 4, center + 5, center + 6, center + 7],
                    "waits": [5000.0, 100.0, 150.0, 100.0, 4650.0]}
            rows.append({"center": center, "replicate": seed, "path": path})
        draws = np.tile(np.arange(REPLICATES), (40, 1))
        result, joint = summarize_window(rows, draws)
        self.assertIsNone(result["target"]["joint_ratio"])
        self.assertEqual(result["off_target_peaks"], [94])
        for side in ("below", "above"):
            self.assertEqual(result["by_start"][side]["reached_target"], 0)
            self.assertEqual(result["by_start"][side]["late_target_paths"], 0)
        self.assertIsNone(_confirmed_lower(joint))

    def test_undefined_draws_do_not_create_a_confirmatory_lower_limit(self):
        values = np.r_[np.full(4, np.nan), np.full(96, 1.25)]
        self.assertIsNone(_confirmed_lower(values))
        self.assertEqual(_confirmed_lower(np.full(100, 1.25)), 1.25)
