from unittest import TestCase

import numpy as np
from numpy.testing import assert_allclose

from examples.v44_dwell import center_ratios, selection_passes
from fraymus.model import PHI
from fraymus.ring_dynamics import (
    Visits, _gates, _ring_sweep, ring_hopping, time_occupation, upper_edge_state,
    visit_statistics,
)


class RingPropagatorTests(TestCase):
    def test_hopping_normalizes_the_same_energy_scale_for_each_geometry(self):
        for size in (11, 12):
            with self.subTest(size=size):
                uniform = ring_hopping(size, None)
                golden = ring_hopping(size, PHI**-2)
                assert_allclose(uniform, 1.0)
                self.assertGreater(golden.std(), 0.0)
                self.assertAlmostEqual(golden.mean(), 1.0, places=14)

    def test_symmetric_step_converges_to_dense_hamiltonian_on_odd_and_even_rings(self):
        for size in (5, 6):
            with self.subTest(size=size):
                hopping = ring_hopping(size, PHI**-2)
                indices = np.arange(size)
                matrix = np.zeros((size, size))
                matrix[indices, (indices + 1) % size] = hopping
                matrix += matrix.T.copy()
                energies, basis = np.linalg.eigh(matrix)
                initial = np.exp(0.7j * indices**2) / np.sqrt(size)
                errors = []
                for dt in (0.2, 0.1):
                    expected = basis @ (np.exp(-1j * dt * energies) * (basis.T @ initial))
                    state = initial[None, :].copy()
                    _ring_sweep(state, np.array([size - 1]),
                                _gates(hopping[:-1:2][None, :], dt / 2),
                                _gates(hopping[1:-1:2][None, :], dt / 2),
                                _gates(hopping[-1:], dt))
                    self.assertAlmostEqual(np.linalg.norm(state), 1.0, places=13)
                    errors.append(np.linalg.norm(state[0] - expected))
                self.assertLess(errors[1], errors[0] / 6)


class FirstPassageTests(TestCase):
    def test_growth_only_has_a_geometric_waiting_time(self):
        dt, rate = 0.5, 0.2
        visits = visit_statistics([5, 6], PHI**-2, dt=dt, growth_rate=rate,
                                  loss_rate=0, contacts=(0, 0.5),
                                  contact_width=2, tolerance=1e-10)
        assert_allclose(visits.dwell, dt / -np.expm1(-dt * rate), atol=1e-8, rtol=0)
        assert_allclose(visits.growth + visits.tail, 1.0, atol=1e-12, rtol=0)
        assert_allclose(visits.loss, 0.0)

    def test_full_contact_has_the_closed_form_competing_probabilities(self):
        dt, growth, loss = 0.3, 0.2, 0.65
        visits = visit_statistics([5], PHI**-2, dt=dt, growth_rate=growth,
                                  loss_rate=loss, contact_width=5, tolerance=1e-10)
        exit_probability = -np.expm1(-dt * (growth + loss))
        birth_probability = -np.expm1(-dt * growth)
        assert_allclose(visits.dwell, dt / exit_probability, atol=1e-8, rtol=0)
        assert_allclose(visits.growth, birth_probability / exit_probability, atol=1e-9, rtol=0)
        assert_allclose(visits.growth + visits.loss + visits.tail, 1.0, atol=1e-12, rtol=0)

    def test_partial_contacts_conserve_probability_and_bound_the_tail(self):
        visits = visit_statistics([7, 8, 9], PHI**-2, dt=0.2, growth_rate=0.15,
                                  contact_width=3, tolerance=1e-10)
        self.assertTrue(np.all(visits.loss > 0))
        self.assertTrue(np.all(visits.tail <= 1e-10))
        assert_allclose(visits.growth + visits.loss + visits.tail, 1.0, atol=1e-12, rtol=0)

    def test_explicit_edge_preparations_keep_the_same_bath_rules(self):
        sizes = (7, 8)
        vectors = [upper_edge_state(size, None) for size in sizes]
        parameters = {"dt": 0.4, "growth_rate": 0.2, "contact_width": 3}
        uniform = visit_statistics(sizes, None, **parameters)
        edge = visit_statistics(sizes, None, initial_states=vectors, **parameters)
        assert_allclose(edge.dwell, uniform.dwell, atol=2e-12, rtol=0)
        with self.assertRaises(ValueError):
            visit_statistics(sizes, None, initial_states=[2 * vectors[0], vectors[1]], **parameters)

    def test_reflected_chain_weights_visits_by_their_residence_time(self):
        dwell = np.array([[1.0], [2.0], [4.0]])
        growth = np.full_like(dwell, 0.6)
        loss = np.full_like(dwell, 0.4)
        occupation = time_occupation(Visits(dwell, growth, loss, np.zeros_like(dwell)))
        assert_allclose(occupation, np.array([1, 3, 9]) / 13)
        visit_weights = occupation / dwell[:, 0]
        assert_allclose(visit_weights[:-1] * 0.6, visit_weights[1:] * 0.4)


class SelectionCriterionTests(TestCase):
    def test_ratio_uses_slower_neighbor_and_conservative_tail(self):
        dwell = np.array([[1.0, 2.0], [1.08, 2.1], [1.02, 1.9]])
        tail = np.array([[0.0, 0.1], [0.0, 0.0], [0.01, 0.0]])
        assert_allclose(center_ratios(dwell, 1, tail), [1.08 / 1.03, 1.0])

    def test_positive_result_requires_both_resolutions_and_distinct_controls(self):
        passed = {"windows": [{"passes": True}, {"passes": True}]}
        failed = {"windows": [{"passes": True}, {"passes": False}]}
        self.assertTrue(selection_passes([passed, passed, failed, failed]))
        self.assertFalse(selection_passes([passed, failed, failed, failed]))
        self.assertFalse(selection_passes([passed, passed, passed, failed]))
