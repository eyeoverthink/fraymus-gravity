from unittest import TestCase

import numpy as np
from numpy.testing import assert_allclose, assert_array_equal

from examples.v46_reservoir import TEMPERATURE, WIDTHS, biased_reservoirs
from examples.v51_relaxed_ring import STIFFNESS
from examples.v53_live_geometry import ADVANCES, GRID, TIME, _spectrum
from examples.v54_site_loss import _bounds, _loss
from fraymus.growth_front import deposition_history, grow_rings, relaxed_ring
from fraymus.live_growth import birth, initialize_ring
from fraymus.reservoir_rates import canonical
from fraymus.site_loss import deletion_geometries, resolve_deletion, thin_jump


class SiteLossTests(TestCase):
    def setUp(self):
        self.phases = deposition_history(14, ADVANCES[0])
        self.rings = grow_rings(self.phases, TIME, STIFFNESS)
        self.state = initialize_ring(self.rings, self.phases, 12)
        self.candidates = deletion_geometries(self.state, TIME, STIFFNESS)

    def test_batched_geometries_preserve_order_including_the_seam(self):
        for slot in (0, 3, 11):
            parent = resolve_deletion(self.state, self.candidates, slot)
            direct = relaxed_ring(np.delete(self.state.ring.coordinates, slot), TIME, STIFFNESS, slot)
            assert_allclose(parent.ring.coordinates, direct.coordinates, rtol=0, atol=1e-15)
            assert_allclose(parent.ring.energy, direct.energy, rtol=0, atol=1e-15)
            assert_array_equal(parent.birth_ranks, np.delete(self.state.birth_ranks, slot))
            assert_array_equal(parent.deposit_ticks, self.state.deposit_ticks)
            self.assertEqual(parent.tick, self.state.tick + 1)
        parent = resolve_deletion(self.state, self.candidates, int(np.argmin(self.state.birth_ranks)))
        child = birth(parent, self.phases, None, ADVANCES[0], TIME, STIFFNESS, GRID, running=True)
        self.assertEqual(len(set(child.birth_ranks)), 12)
        self.assertEqual(int(max(child.birth_ranks)), 12)

    def test_thinning_envelope_bounds_every_actual_channel(self):
        for uniform in (False, True):
            spectrum = _spectrum(self.state, uniform)
            probability, _ = canonical(spectrum.energies, TEMPERATURE)
            for width in WIDTHS:
                bath = biased_reservoirs(width)
                limits = _bounds(self.state, spectrum, probability, self.candidates, bath, uniform)
                exact = []
                for slot in range(len(probability)):
                    candidate = resolve_deletion(self.state, self.candidates, slot)
                    exact.append(_loss(candidate, self.state, _spectrum(candidate, uniform), spectrum,
                                       probability, bath, uniform) / len(probability))
                self.assertTrue(np.all(np.array(exact) <= limits * (1 + 1e-12)))
                self.assertGreater(min(exact), 0)
                if not uniform:
                    self.assertGreater(max(exact) / min(exact), 1.1)

    def test_thinning_accounts_for_the_wait_on_rejected_sites(self):
        class Retry:
            def random(self, size=None):
                return 0.99 if size is None else np.array([0.5, 0.0])

        elapsed, slot, attempts = thin_jump(0.2, np.array([0.1, 0.4]), (0.25, 0.6), Retry(), lambda slot: 0.2)
        self.assertEqual((slot, attempts), (-1, 1))
        self.assertAlmostEqual(elapsed, (-np.log(0.75) - np.log(0.5)) / 0.7)

    def test_thinning_samples_the_unbounded_clock_and_site_distribution(self):
        rng = np.random.default_rng(54)
        true = np.array([0.5, 0.1, 0.15])
        sample = [thin_jump(true[0], np.array([0.2, 0.4]), rng.random(2), rng, lambda site: true[site + 1])
                  for _ in range(6000)]
        elapsed, slots, _ = np.array(sample).T
        counts = np.bincount(slots.astype(int) + 1)
        assert_allclose(counts / len(sample), true / true.sum(), rtol=0, atol=0.024)
        self.assertAlmostEqual(float(elapsed.mean()), 1 / true.sum(), delta=0.045)
