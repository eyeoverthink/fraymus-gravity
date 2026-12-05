from math import log
from unittest import TestCase

import numpy as np
from numpy.testing import assert_allclose

from examples.v43_evaporation import mode_loss_control
from fraymus.entropy import vacuum_channels
from fraymus.evaporation import (
    FIXED_REMNANT, NEUTRAL_MODES, READY_TO_RELEASE, TAU, VACUUM, Radiation,
    cut_entropy, decode_basis, emit, encode_state, fusion_outputs, fusion_paths,
    ladder, mean_cut_entropy, mean_evaporation_curve, recover_state,
    sector_dimensions, terminal_codewords, valid_path,
)
from fraymus.model import PHI


class ChargeAndCapacityTests(TestCase):
    def test_matched_cut_sectors_exhaust_the_exact_vacuum_dimension(self):
        for remaining in range(22):
            emitted = 21 - remaining
            with self.subTest(remaining=remaining):
                self.assertEqual(sum(left * right for left, right in
                                     sector_dimensions(remaining, emitted)), 6765)

    def test_three_neutral_modes_are_needed_in_each_local_sector(self):
        for charge in (VACUUM, TAU):
            with self.subTest(charge=charge):
                inputs = len(fusion_paths(5, charge))
                pair_choices = len({pair for pair, _ in terminal_codewords(charge)})
                self.assertLess(2 * pair_choices, inputs)
                self.assertGreaterEqual(NEUTRAL_MODES * pair_choices, inputs)
        self.assertEqual(vacuum_channels(19), 2584)
        self.assertLess(2 * vacuum_channels(19), vacuum_channels(21))

    def test_every_basis_path_preserves_charge_at_every_step_and_decodes(self):
        counts = ladder(8)
        words = set()
        paths = fusion_paths(counts[0], VACUUM)
        for original in paths:
            remaining, outside = original, (VACUUM,)
            for next_cells in counts[1:]:
                previous_outside = outside
                remaining, outside = emit(remaining, outside, next_cells)
                self.assertTrue(valid_path(remaining))
                self.assertEqual(len(remaining) - 1, next_cells)
                if isinstance(outside, Radiation):
                    self.assertTrue(valid_path(outside.outer_path))
                    self.assertEqual(outside.outer_path[-1], VACUUM)
                    self.assertIn(outside.outer_path[0], fusion_outputs(TAU, outside.pair_charge))
                    self.assertIn(outside.mode, range(NEUTRAL_MODES))
                    if next_cells == 3:
                        self.assertEqual(remaining, READY_TO_RELEASE)
                        self.assertEqual(outside.outer_path, previous_outside)
                        self.assertFalse(outside.lone_tau_emitted)
                    else:
                        self.assertEqual(remaining, FIXED_REMNANT)
                        self.assertEqual(outside, previous_outside._replace(lone_tau_emitted=True))
                else:
                    self.assertTrue(valid_path(outside))
                    self.assertEqual(remaining[-1], outside[0])
                    self.assertEqual(remaining + outside[1:], original)
            self.assertEqual(decode_basis(outside), original)
            words.add(outside)
        self.assertEqual(len(words), 6765)


class QuantumStateTests(TestCase):
    def test_reference_entanglement_recovers_from_radiation_alone(self):
        counts = ladder(7)
        paths = fusion_paths(counts[0], VACUUM)
        rng = np.random.default_rng(18)
        gaussian = rng.normal(size=(len(paths), 3)) + 1j * rng.normal(size=(len(paths), 3))
        code, _ = np.linalg.qr(gaussian)
        original = code / np.sqrt(3)
        words = encode_state(paths, counts, original)
        encoded = np.asarray(list(words.values()))
        assert_allclose(encoded.conj().T @ encoded, np.eye(3) / 3, atol=1e-14)
        recovered = recover_state(dict(reversed(tuple(words.items()))), paths)
        assert_allclose(recovered, original, atol=1e-14)
        self.assertAlmostEqual(abs(np.vdot(original, recovered))**2, 1.0, places=14)

    def test_tracing_out_neutral_modes_destroys_the_control_bell_pair(self):
        intact, after_loss = mode_loss_control(ladder(8))
        self.assertAlmostEqual(intact, 1.0, places=14)
        self.assertAlmostEqual(after_loss, 0.25, places=14)

    def test_ordinary_cut_trace_keeps_the_shannon_entropy_of_sector_weights(self):
        amplitudes = np.array([np.sqrt(0.75), 0.5j])
        self.assertAlmostEqual(cut_entropy(amplitudes, 4, 2), -0.75 * log(0.75) - 0.25 * log(0.25))
        self.assertAlmostEqual(mean_cut_entropy(2, 2), 0.5)

    def test_finite_peaks_tie_and_large_ladder_peak_approaches_phi_inverse_squared(self):
        counts = ladder(8)
        curve = mean_evaporation_curve(counts)
        assert_allclose(curve[1:3] / log(6765), 0.3919300643696, atol=1e-12, rtol=0)
        self.assertEqual(curve[-2:].tolist(), [0.0, 0.0])
        self.assertAlmostEqual(curve.max(), curve[1])

        counts = ladder(24)
        cells = counts[0]
        scale = log(vacuum_channels(cells))
        self.assertAlmostEqual(mean_evaporation_curve(counts).max() / scale, PHI**-2, places=4)
        self.assertAlmostEqual(mean_cut_entropy(cells // 2, cells - cells // 2) / scale,
                               0.5, places=4)
