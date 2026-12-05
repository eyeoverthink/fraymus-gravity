from unittest import TestCase

import numpy as np
from numpy.testing import assert_allclose

from examples.v46_reservoir import CENTERS, GEOMETRIES, selection_passes
from fraymus.model import PHI
from fraymus.reservoir_rates import (
    Link, Rates, Reservoir, Spectrum, collective_insertion_link, energy_steady_state, grand_size_weights,
    insertion_link, reservoir_rates, ring_spectrum, size_steady_state,
    thermalized_rates,
)
from fraymus.resizing_rings import insert_vacancy, insertion_index


class CouplingAndRateTests(TestCase):
    def test_insertion_matrix_elements_use_only_the_split_bond(self):
        size = 8
        rotation = PHI**-2
        lower = ring_spectrum(size, rotation, 0.2)
        upper = ring_spectrum(size + 1, rotation, 0.2)
        link = insertion_link(lower, upper, rotation, 2.0)
        position = insertion_index(size, rotation)
        bond = [(position - 1) % size, position % size]
        projection = np.zeros((size, size))
        projection[bond, bond] = 1
        embedding = insert_vacancy(np.eye(size), position).T
        expected = upper.vectors.T @ embedding @ projection @ lower.vectors
        assert_allclose(link.overlap_squared, expected.T**2, atol=1e-14)
        assert_allclose(link.energies, 2.0 + upper.energies[None, :] - lower.energies[:, None])
        self.assertAlmostEqual(float(link.overlap_squared.sum()), 2.0, places=13)

    def test_reservoir_has_local_grand_canonical_detailed_balance(self):
        bath = Reservoir(0.25, 1.9, 2.0, 0.18, 0.7)
        link = Link(np.array([[1.4, 2.0, 2.6]]), np.array([[0.2, 0.8, 0.5]]))
        rates = reservoir_rates(link, (bath,))
        assert_allclose(rates.growth / rates.loss,
                        np.exp(-(link.energies - bath.chemical_potential) / bath.temperature))
        assert_allclose(rates.growth + rates.loss, link.overlap_squared * bath.strength /
                        (1 + ((link.energies - bath.center) / bath.width)**2))

    def test_independent_reservoirs_add_rates(self):
        link = Link(np.array([[1.8, 2.2, 2.6]]), np.array([[0.0, 1.0, 0.4]]))
        source = Reservoir(0.25, 2.28, 2.16, 0.18)
        drain = Reservoir(0.25, 1.72, 1.84, 0.18)
        first = reservoir_rates(link, (source,))
        second = reservoir_rates(link, (drain,))
        summed = reservoir_rates(link, (source, drain))
        assert_allclose(summed.growth, first.growth + second.growth)
        assert_allclose(summed.loss, first.loss + second.loss)
        self.assertEqual(summed.growth[0, 0], 0)


class CollectiveCouplingTests(TestCase):
    def test_coherent_and_site_resolved_matrix_elements_match_explicit_operators(self):
        size = 4
        rotation = PHI**-2
        rng = np.random.default_rng(47)
        systems = []
        for dimension in (size, size + 1):
            random = rng.normal(size=(dimension, dimension)) + 1j * rng.normal(size=(dimension, dimension))
            vectors, _ = np.linalg.qr(random)
            systems.append(Spectrum(np.linspace(-0.4, 0.4, dimension), vectors))
        lower, upper = systems
        position = insertion_index(size, rotation)
        embedding = insert_vacancy(np.eye(size), position).T
        expected = upper.vectors.conj().T @ embedding @ lower.vectors
        channels = [upper.vectors.conj().T @ np.outer(embedding[:, site], lower.vectors[site])
                    for site in range(size)]
        coherent = collective_insertion_link(lower, upper, rotation, 2)
        resolved = collective_insertion_link(lower, upper, rotation, 2, distinguish_sites=True)
        assert_allclose(coherent.overlap_squared, (2 / size) * np.abs(expected.T)**2)
        assert_allclose(resolved.overlap_squared, (2 / size) *
                        sum(np.abs(channel.T)**2 for channel in channels))
        assert_allclose(coherent.energies, resolved.energies)
        assert_allclose(coherent.overlap_squared.sum(axis=1), 2 / size, atol=1e-14)
        for link in (coherent, resolved, insertion_link(lower, upper, rotation, 2)):
            self.assertAlmostEqual(float(link.overlap_squared.sum()), 2.0, places=13)
        self.assertGreater(np.max(np.abs(coherent.overlap_squared - resolved.overlap_squared)), 1e-2)

    def test_spatial_phase_modulates_old_sites_before_insertion(self):
        size = 7
        winding = 2
        rotation = PHI**-2
        rng = np.random.default_rng(48)
        spectra = []
        for dimension in (size, size + 1):
            random = rng.normal(size=(dimension, dimension)) + 1j * rng.normal(size=(dimension, dimension))
            vectors, _ = np.linalg.qr(random)
            spectra.append(Spectrum(np.linspace(-0.3, 0.3, dimension), vectors))
        lower, upper = spectra
        coordinates = np.sort(np.remainder(rotation * np.arange(size), 1.0))
        phases = np.diag(np.exp(2j * np.pi * winding * coordinates))
        vacant = insert_vacancy(np.eye(size), insertion_index(size, rotation)).T
        explicit = np.sqrt(2 / size) * upper.vectors.conj().T @ vacant @ phases @ lower.vectors
        phased = collective_insertion_link(lower, upper, rotation, 2, winding=winding)
        assert_allclose(phased.overlap_squared, np.abs(explicit.T)**2, atol=1e-14)
        self.assertAlmostEqual(float(phased.overlap_squared.sum()), 2, places=13)
        with self.assertRaises(TypeError):
            collective_insertion_link(lower, upper, rotation, 2, winding=0.5)

    def test_phase_reversal_for_real_modes_and_site_label_invariance(self):
        rotation = PHI**-2
        lower = ring_spectrum(21, rotation, 0.2)
        upper = ring_spectrum(22, rotation, 0.2)
        args = (lower, upper, rotation, 2)
        reference = collective_insertion_link(*args)
        phased = collective_insertion_link(*args, winding=1)
        reversed_phase = collective_insertion_link(*args, winding=-1)
        assert_allclose(phased.overlap_squared, reversed_phase.overlap_squared, atol=1e-14)
        self.assertGreater(np.abs(phased.overlap_squared - reference.overlap_squared).sum(), 0.1)
        assert_allclose(collective_insertion_link(*args, distinguish_sites=True).overlap_squared,
                        collective_insertion_link(*args, distinguish_sites=True, winding=2).overlap_squared,
                        atol=0, rtol=0)

    def test_phase_energy_mismatch_for_uniform_hopping_has_a_bond_difference_identity(self):
        size, hopping, winding = 14, 0.2, 2
        rotation = PHI**-2
        lower = ring_spectrum(size, None, hopping)
        upper = ring_spectrum(size + 1, None, hopping)
        link = collective_insertion_link(lower, upper, rotation, 2, winding=winding)
        coordinates = np.sort(np.remainder(rotation * np.arange(size), 1.0))
        phases = np.exp(2j * np.pi * winding * coordinates)
        squared_differences = np.abs(phases - np.roll(phases, -1))**2
        split = (insertion_index(size, rotation) - 1) % size
        expected = hopping**2 / size * (4 + 2 * (squared_differences.sum() - squared_differences[split]))
        actual = np.average((link.energies - 2)**2, weights=link.overlap_squared)
        self.assertAlmostEqual(float(actual), float(expected), places=13)

    def test_uniform_ring_coherent_energy_mismatch_is_two_hoppings_over_sqrt_size(self):
        hopping = 0.2
        for size in (6, 15, 32):
            lower = ring_spectrum(size, None, hopping)
            upper = ring_spectrum(size + 1, None, hopping)
            link = collective_insertion_link(lower, upper, PHI**-2, 2)
            mean_square = np.average((link.energies - 2)**2, weights=link.overlap_squared)
            self.assertAlmostEqual(float(mean_square), 4 * hopping**2 / size, places=13)

    def test_both_collective_models_recover_grand_size_weights(self):
        rotation = PHI**-2
        spectra = [ring_spectrum(size, rotation, 0.2) for size in range(7, 11)]
        bath = Reservoir(0.25, 2, 2, 0.18)
        baseline = grand_size_weights(spectra, bath.temperature, 2, bath.chemical_potential)
        for distinguish in (False, True):
            with self.subTest(distinguish_sites=distinguish):
                edges = [reservoir_rates(collective_insertion_link(
                    lower, upper, rotation, 2, distinguish_sites=distinguish), (bath,))
                    for lower, upper in zip(spectra, spectra[1:])]
                thermalized = size_steady_state(thermalized_rates(spectra, edges, bath.temperature))
                resolved = energy_steady_state(edges)
                assert_allclose(thermalized.occupancy, baseline, atol=1e-13)
                assert_allclose(resolved.occupancy, baseline, atol=1e-13)


class StationarityTests(TestCase):
    def setUp(self):
        rotation = PHI**-2
        self.bath = Reservoir(0.25, 1.91, 2.0, 0.18)
        self.spectra = [ring_spectrum(size, rotation, 0.2) for size in range(6, 10)]
        self.links = [insertion_link(lower, upper, rotation, 2.0)
                      for lower, upper in zip(self.spectra, self.spectra[1:])]
        self.edges = [reservoir_rates(link, (self.bath,)) for link in self.links]

    def test_thermalized_chain_recovers_gibbs_weights_and_relaxes_from_either_end(self):
        rates = thermalized_rates(self.spectra, self.edges, self.bath.temperature)
        result = size_steady_state(rates)
        expected = grand_size_weights(self.spectra, self.bath.temperature,
                                      2.0, self.bath.chemical_potential)
        assert_allclose(result.occupancy, expected, atol=1e-14)
        assert_allclose(result.occupancy[:-1] * rates.growth, result.occupancy[1:] * rates.loss)
        self.assertLess(result.endpoint_tv_after_ten_times, 1e-3)

    def test_energy_resolved_generator_recovers_gibbs_probabilities(self):
        result = energy_steady_state(self.edges)
        energies = np.concatenate([
            spectrum.energies + len(spectrum.energies) * (2.0 - self.bath.chemical_potential)
            for spectrum in self.spectra
        ])
        expected = np.exp(-energies / self.bath.temperature)
        assert_allclose(result.populations, expected / expected.sum(), atol=1e-13)
        self.assertLess(result.stationarity_error, 1e-13)

    def test_uncoupled_energy_states_keep_only_their_initial_probability(self):
        edges = [Rates(np.array([[0.2, 0.0]]), np.array([[0.1, 0.0]]))]
        with self.assertRaises(ValueError):
            energy_steady_state(edges)
        from_lower = energy_steady_state(edges, initial=[1, 0, 0])
        assert_allclose(from_lower.populations, [1 / 3, 2 / 3, 0])
        self.assertEqual(from_lower.isolated_states, 1)
        partly_dark = energy_steady_state(edges, initial=[0.75, 0, 0.25])
        assert_allclose(partly_dark.populations, [0.25, 0.5, 0.25])
        assert_allclose(partly_dark.occupancy, [0.25, 0.75])
        assert_allclose(partly_dark.dwell, [5, 15])

    def test_zero_hopping_thermalized_chain_counts_ring_dimensions(self):
        sizes = np.arange(6, 10)
        rotation = PHI**-2
        spectra = [ring_spectrum(size, rotation, 0.0) for size in sizes]
        bath = Reservoir(0.25, 2, 2, 0.18)
        edges = [reservoir_rates(insertion_link(lower, upper, rotation, 2), (bath,))
                 for lower, upper in zip(spectra, spectra[1:])]
        rates = thermalized_rates(spectra, edges, bath.temperature)
        assert_allclose(rates.growth, 1 / sizes[:-1])
        assert_allclose(rates.loss, 1 / sizes[1:])
        assert_allclose(size_steady_state(rates).occupancy, sizes / sizes.sum())

    def test_reflected_chain_dwell_and_stationary_ratios(self):
        result = size_steady_state(Rates(np.array([2., 3.]), np.array([1., 2.])))
        assert_allclose(result.occupancy, np.array([1, 2, 3]) / 6)
        assert_allclose(result.dwell, [0.5, 0.25, 0.5])

    def test_selection_requires_both_golden_widths_and_specificity(self):
        rows = [{"center": center, "geometry": name, "width": width, "passes": name == "Golden angle"}
                for center in CENTERS for name, _, _, widths in GEOMETRIES for width in widths]
        self.assertTrue(selection_passes(rows))
        self.assertFalse(selection_passes(rows[:-1]))
        rows[1]["passes"] = False
        self.assertFalse(selection_passes(rows))
