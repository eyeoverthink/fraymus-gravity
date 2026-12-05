from unittest import TestCase

import numpy as np
from numpy.testing import assert_allclose, assert_array_equal

from examples.v45_resize import CENTERS, CONDITIONS, bootstrap_dwell, selection_passes
from fraymus.model import PHI
from fraymus.resizing_rings import (
    Trajectories, _resize_attempts, deletion_components, insert_vacancy, insertion_index,
    simulate_sizes,
)
from fraymus.ring_dynamics import visit_statistics


class ResizeChannelTests(TestCase):
    def test_insertion_keeps_amplitudes_on_their_original_coordinates(self):
        angle = PHI**-2
        old_order = np.argsort(np.remainder(np.arange(8) * angle, 1.0))
        new_order = np.argsort(np.remainder(np.arange(9) * angle, 1.0))
        position = insertion_index(8, angle)
        self.assertEqual(new_order[position], 8)
        assert_array_equal(np.delete(new_order, position), old_order)
        state = old_order + 1j * np.arange(8)
        state /= np.linalg.norm(state)
        grown = insert_vacancy(state, position)
        self.assertEqual(grown[position], 0)
        assert_allclose(np.delete(grown, position), state)
        self.assertAlmostEqual(np.linalg.norm(grown), 1)

    def test_deletion_preserves_trace_with_distinct_environment_outcomes(self):
        basis = np.eye(5, dtype=complex)
        for position in range(len(basis)):
            with self.subTest(position=position):
                surviving, transferred = deletion_components(basis, position)
                completeness = surviving @ surviving.conj().T + transferred @ transferred.conj().T
                assert_allclose(completeness, basis, atol=1e-14)
                self.assertEqual(transferred[position, position % 4], 1)
        initial = np.array([1, 1j, 0, 0, 1]) / np.sqrt(3)
        surviving, transferred = deletion_components(initial, 4)
        assert_allclose(surviving, initial[:4])
        assert_allclose(transferred, [initial[4], 0, 0, 0])

    def test_jump_handler_carries_state_for_growth_loss_and_reflection(self):
        sizes = np.arange(3, 6)
        insertion = (1, 2)
        slots = np.array([0, 1, 1, 2, 0])
        state = np.array([[0, 1j, 0, 0, 0],
                          [0, 0, 1, 0, 0],
                          [0, 1j, 0, 0, 0],
                          [0, 0, 1, 0, 0],
                          [1, 0, 0, 0, 0]])
        births = np.array([True, False, False, True, False])
        losses = ~births
        transfers = _resize_attempts(state, slots, sizes, insertion, births, losses,
                                     np.random.default_rng(45), True)
        assert_array_equal(slots, (1, 0, 0, 2, 0))
        assert_allclose(state,
                        [[0, 0, 1j, 0, 0], [0, 1, 0, 0, 0], [0, 1j, 0, 0, 0],
                         [0, 0, 1, 0, 0], [1, 0, 0, 0, 0]])
        self.assertEqual(transfers, 1)


class TrajectoryTests(TestCase):
    def test_carried_states_remain_normalized_and_stay_on_their_sizes(self):
        result = simulate_sizes(range(5, 10), PHI**-2, insertion_angle=PHI**-2, dt=0.5,
                                growth_rate=0.15, loss_rate=0.7,
                                contacts=(0, 1 / 3, 2 / 3), contact_width=4, walkers=16,
                                burn_steps=100, sample_steps=400, rng=np.random.default_rng(45))
        assert_array_equal(result.ticks.sum(axis=1), 400)
        assert_allclose(np.linalg.norm(result.final_states, axis=1), 1.0, atol=1e-14)
        inactive = np.arange(result.final_states.shape[1]) >= result.final_sizes[:, None]
        assert_array_equal(result.final_states[inactive], 0)
        self.assertGreater(result.transfers, 0)
        self.assertTrue(np.all(result.visits >= result.losses))

    def test_reset_trajectories_reproduce_the_exact_bath_reference(self):
        sizes = np.arange(8, 11)
        bath = dict(dt=0.5, growth_rate=0.075, loss_rate=0.2,
                    contacts=(0, 1 / 3, 2 / 3), contact_width=4)
        result = simulate_sizes(sizes, PHI**-2, insertion_angle=PHI**-2, walkers=32,
                                burn_steps=200, sample_steps=3500, rng=np.random.default_rng(41),
                                carry=False, **bath)
        exact = visit_statistics(sizes, PHI**-2, **bath).dwell.mean(axis=1)
        measured = bath["dt"] * result.ticks.sum(axis=0) / result.visits.sum(axis=0)
        assert_allclose(measured, exact, rtol=0.08)
        self.assertEqual(result.transfers, 0)

    def test_bootstrap_resamples_whole_trajectories_and_detects_a_known_ratio(self):
        visits = np.array([[2, 2, 2, 2, 2], [3, 3, 3, 3, 3]])
        dwell_ticks = np.array([10, 20, 24, 16, 10])
        ticks = visits * dwell_ticks
        equivalent = Trajectories(ticks, visits, np.zeros_like(visits), 0,
                                  np.array([5, 6]), np.zeros((2, 6)))
        dwell, ratio, interval = bootstrap_dwell(equivalent, 0.5, np.random.default_rng(45))
        assert_allclose(dwell, dwell_ticks * 0.5)
        self.assertAlmostEqual(ratio, 1.2)
        assert_allclose(interval, [1.2, 1.2])

    def test_selection_requires_complete_results_and_two_specificity_controls(self):
        rows = [{"center": center, "label": label, "passes": condition < 2}
                for center in CENTERS for condition, (label, *_) in enumerate(CONDITIONS)]
        self.assertIsNone(selection_passes(rows[:-1]))
        self.assertTrue(selection_passes(rows))
        rows[0]["passes"] = False
        self.assertFalse(selection_passes(rows))
        rows[0]["passes"] = True
        for row in rows:
            if row["label"] == "Uniform hopping":
                row["passes"] = True
        self.assertFalse(selection_passes(rows))
