from unittest import TestCase

import numpy as np
from numpy.testing import assert_allclose, assert_array_equal

from examples.v46_reservoir import ALTERNATE, GOLDEN, HOPPING
from examples.v51_relaxed_ring import STIFFNESS, free_spectrum, ring_at_anchor, window_links
from fraymus.reservoir_rates import collective_insertion_link, ring_spectrum
from fraymus.ring_dynamics import ring_hamiltonian
from fraymus.ring_elasticity import elastic_energy, relax_ring


class RelaxationTests(TestCase):
    def test_fft_solution_matches_the_dense_elastic_minimizer(self):
        size, anchor = 13, 0.3
        rigid = relax_ring(size, GOLDEN, STIFFNESS, None)
        relaxed = relax_ring(size, GOLDEN, STIFFNESS, anchor)
        difference = np.roll(np.eye(size), -1, axis=0) - np.eye(size)
        strain = size * rigid.gaps - 1
        hessian = STIFFNESS * difference.T @ difference + anchor * np.eye(size)
        u = np.linalg.solve(hessian, -STIFFNESS * difference.T @ strain)
        assert_allclose(relaxed.displacements, u, rtol=0, atol=1e-14)
        expected_gaps = np.diff(np.r_[relaxed.coordinates, relaxed.coordinates[0] + 1])
        assert_allclose(relaxed.gaps, expected_gaps, rtol=0, atol=1e-15)
        self.assertTrue(np.all(relaxed.gaps > 0))
        self.assertAlmostEqual(relaxed.energy, (STIFFNESS * np.sum((strain + difference @ u)**2)
                                                + anchor * np.sum(u**2)) / 2)

    def test_released_and_rigid_limits_have_expected_geometry_and_energy(self):
        for angle in (GOLDEN, ALTERNATE, None):
            free, free_matrix = ring_at_anchor(23, angle, 0)
            assert_allclose(np.diff(free.coordinates), np.full(22, 1 / 23))
            assert_array_equal(free.gaps, np.full(23, 1 / 23))
            self.assertAlmostEqual(float(free.displacements.mean()), 0)
            self.assertEqual(free.energy, 0)
            assert_array_equal(free_matrix, ring_hamiltonian(23, None, -HOPPING))
            rigid, rigid_matrix = ring_at_anchor(23, angle, None)
            self.assertEqual(rigid.energy, elastic_energy(23, angle, STIFFNESS))
            assert_array_equal(rigid_matrix, ring_hamiltonian(23, angle, -HOPPING))

    def test_energy_increases_as_anchors_stiffen(self):
        energies = [relax_ring(39, ALTERNATE, STIFFNESS, anchor).energy
                    for anchor in (0, 0.01, 0.1, 1, 10, None)]
        self.assertTrue(np.all(np.diff(energies) > 0))

    def test_free_bloch_vectors_are_orthonormal_eigenmodes(self):
        spectrum = free_spectrum(15)
        matrix = ring_hamiltonian(15, None, -HOPPING)
        assert_allclose(spectrum.vectors.conj().T @ spectrum.vectors, np.eye(15), atol=1e-14)
        assert_allclose(matrix @ spectrum.vectors, spectrum.vectors * spectrum.energies, atol=1e-14)

    def test_moving_phase_coordinates_preserves_strength_and_ignores_origin(self):
        lower, upper = ring_spectrum(12, GOLDEN, HOPPING), ring_spectrum(13, GOLDEN, HOPPING)
        coordinates = relax_ring(12, GOLDEN, STIFFNESS, 0.4).coordinates
        moved = collective_insertion_link(lower, upper, GOLDEN, 2.0, winding=1, coordinates=coordinates)
        rotated = collective_insertion_link(lower, upper, GOLDEN, 2.0, winding=1, coordinates=coordinates + 0.18)
        rigid = collective_insertion_link(lower, upper, GOLDEN, 2.0, winding=1)
        assert_allclose(moved.overlap_squared, rotated.overlap_squared, atol=1e-14)
        self.assertAlmostEqual(float(moved.overlap_squared.sum()), 2.0)
        self.assertGreater(np.max(np.abs(moved.overlap_squared - rigid.overlap_squared)), 1e-4)

    def test_relaxed_link_includes_the_energy_difference_in_both_directions(self):
        sizes = (12, 13)
        spectra, (link,) = window_links(sizes, GOLDEN, GOLDEN, 0.1)
        assert_allclose(link.energies, 2 + spectra[1].energies[None, :] - spectra[0].energies[:, None], atol=1e-14)
