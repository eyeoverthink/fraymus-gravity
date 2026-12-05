from unittest import TestCase

import numpy as np
from numpy.testing import assert_allclose

from examples.v52_growth_front import prepared_links
from fraymus.growth_front import deposition_history, grow_rings, relax_coordinates
from fraymus.reservoir_rates import collective_insertion_link, ring_spectrum


class GrowthFrontTests(TestCase):
    def test_deposits_minimize_repulsion_and_mirror_with_tie_direction(self):
        step = 0.25
        front = deposition_history(12, step)
        reflected = deposition_history(12, step, direction=-1)
        assert_allclose(np.sin(np.pi * (front + reflected)), 0, atol=1e-12)
        self.assertAlmostEqual(front[1], 0.5)
        grid = np.arange(2048) / 2048
        for birth in range(1, len(front)):
            radial_offset = step * np.arange(birth, 0, -1)
            candidates = np.r_[front[birth], grid]
            theta = np.pi * (candidates[:, None] - front[:birth])
            distance_squared = radial_offset**2 + 4 * (1 + radial_offset) * np.sin(theta)**2
            values = np.sum(distance_squared**-1.5, axis=1)
            self.assertLessEqual(values[0] - values[1:].min(), 1e-12)

    def test_free_ring_step_matches_dense_periodic_diffusion(self):
        positions = np.array([-0.13, -0.08, 0.2, 0.63, 0.72])
        size = len(positions)
        time = 0.41
        spacing = np.arange(size) / size
        eye = np.eye(size)
        laplacian = 2 * eye - np.roll(eye, 1, axis=0) - np.roll(eye, -1, axis=0)
        eigenvalues, vectors = np.linalg.eigh(laplacian)
        expected = spacing + vectors @ (np.exp(-time * eigenvalues) * (vectors.T @ (positions - spacing)))
        result = relax_coordinates(positions, time)
        assert_allclose(result, expected, atol=1e-15)
        assert_allclose(relax_coordinates(positions + 0.37, time), result + 0.37, atol=1e-15)

    def test_free_relaxation_handles_coincident_births_and_lowers_strain(self):
        for time in (0.01, 0.1, 1, None):
            rings = grow_rings([0, 0, 0.5, 0.5, 0.1, 0.9], time, 0.4)
            for size, ring in enumerate(rings, 1):
                self.assertTrue(np.all(ring.gaps > 0))
                assert_allclose(ring.gaps.sum(), 1, atol=1e-14)
                self.assertLess(ring.insertion, size)
                if time is None:
                    self.assertEqual(ring.energy, 0)
                    assert_allclose(ring.gaps, np.full(size, 1 / size), atol=1e-15)
        initial = np.array([0.02, 0.07, 0.24, 0.8])
        gap_norms = []
        for time in (0.01, 0.1, 1):
            coordinates = relax_coordinates(initial, time)
            gaps = np.diff(np.r_[coordinates, coordinates[0] + 1])
            gap_norms.append(np.linalg.norm(gaps - 1 / len(initial)))
        self.assertTrue(np.all(np.diff(gap_norms) < 0))

    def test_growth_link_uses_real_insertion_slot_and_energy_change(self):
        history = grow_rings([0.1, 0.7, 0.4, 0.9], 0.01, 0.4)
        states, (link,) = prepared_links(history, [3, 4])
        self.assertEqual(history[3].insertion, 3)
        assert_allclose(link.energies, 2 + states[1].energies[None, :] - states[0].energies[:, None])
        embedded = states[1].vectors[:3]
        phase = np.exp(2j * np.pi * history[2].coordinates)
        expected = (2 / 3) * np.abs(states[0].vectors.T @ (phase[:, None] * embedded.conj()))**2
        assert_allclose(link.overlap_squared, expected, atol=1e-15)

    def test_explicit_insertion_preserves_previous_contact_operator(self):
        lower, upper = ring_spectrum(3, None, 0.2), ring_spectrum(4, None, 0.2)
        default = collective_insertion_link(lower, upper, 0.2, 2.0, winding=1)
        explicit = collective_insertion_link(lower, upper, None, 2.0, winding=1,
                                            coordinates=[0.0, 0.2, 0.4], position=3)
        assert_allclose(default.overlap_squared, explicit.overlap_squared)
        with self.assertRaises(ValueError):
            collective_insertion_link(lower, upper, None, 2.0, position=4)
