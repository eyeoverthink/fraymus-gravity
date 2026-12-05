from unittest import TestCase

import numpy as np
from numpy.testing import assert_allclose, assert_array_equal

from examples.v46_reservoir import SITE_COST, TEMPERATURE, biased_reservoirs
from examples.v53_live_geometry import ADVANCES, GRID, TIME, candidate_link, live_rates
from examples.v51_relaxed_ring import STIFFNESS
from examples.v52_growth_front import _mobile_matrix
from fraymus.growth_front import deposition_history, grow_rings, relax_coordinates
from fraymus.live_growth import birth, gap_memory, initialize_ring, loss, sample_jump
from fraymus.reservoir_rates import Reservoir, Spectrum, canonical, reservoir_rates


class LiveGeometryTests(TestCase):
    def setUp(self):
        self.advance = ADVANCES[0]
        self.phases = deposition_history(14, self.advance)
        self.history = grow_rings(self.phases, TIME, STIFFNESS)
        self.ring = initialize_ring(self.history, self.phases, 9)

    def grow(self, ring, *, running=True):
        return birth(ring, self.phases, None, self.advance, TIME, STIFFNESS, GRID, running=running)

    def test_monotone_growth_matches_prepared_history_exactly(self):
        for running in (False, True):
            born = self.grow(self.ring, running=running)
            assert_array_equal(born.ring.coordinates, self.history[9].coordinates)
            assert_array_equal(born.source_phases, self.phases[:10])
            assert_array_equal(np.sort(born.birth_ranks), np.arange(10))
            self.assertEqual(born.tick, 9)

    def test_loss_carries_survivors_and_ages_sources_without_rewinding(self):
        bigger = self.grow(self.ring)
        smaller = loss(bigger, TIME, STIFFNESS)
        assert_array_equal(smaller.birth_ranks, self.ring.birth_ranks)
        self.assertEqual(smaller.ring.insertion, bigger.ring.insertion)
        exact = relax_coordinates(np.delete(bigger.ring.coordinates, bigger.ring.insertion), TIME)
        assert_array_equal(smaller.ring.coordinates, exact)
        assert_array_equal(smaller.source_phases, bigger.source_phases)
        assert_array_equal(smaller.deposit_ticks, bigger.deposit_ticks)
        self.assertEqual(smaller.tick, bigger.tick + 1)
        self.assertGreater(gap_memory(self.ring, smaller), 1e-4)
        next_birth = self.grow(smaller)
        self.assertNotAlmostEqual(next_birth.source_phases[-1], bigger.source_phases[-1])
        self.assertEqual(self.grow(smaller, running=False).source_phases[-1], bigger.source_phases[-1])

    def test_link_preserves_the_frozen_pair_balance_with_shifted_energies(self):
        upper = self.grow(self.ring)
        lower = loss(upper, TIME, STIFFNESS)
        low = Spectrum(*np.linalg.eigh(_mobile_matrix(lower.ring)))
        high = Spectrum(*np.linalg.eigh(_mobile_matrix(upper.ring)))
        link = candidate_link(lower, upper, low, high, lower.ring.insertion, False)
        bath = Reservoir(TEMPERATURE, SITE_COST, SITE_COST, 0.36)
        rates = reservoir_rates(link, (bath,))
        assert_allclose(rates.growth, rates.loss * np.exp(-(link.energies - SITE_COST) / TEMPERATURE), atol=1e-15)
        self.assertAlmostEqual(float(link.overlap_squared.sum()), 2.0)
        weights, _ = canonical(high.energies, TEMPERATURE)
        growth, loss_rate = live_rates(upper, lower, None, False, (0.36,))[0.36]
        self.assertEqual(growth, 0)
        expected = weights @ reservoir_rates(link, biased_reservoirs(0.36)).loss.sum(axis=0)
        self.assertAlmostEqual(loss_rate, expected)

    def test_jump_draws_preserve_reflection_and_use_total_rate_for_wait(self):
        wait, step = sample_jump(0, 2, 0.5, 0)
        self.assertAlmostEqual(wait, np.log(2) / 2)
        self.assertEqual(step, -1)
        wait, step = sample_jump(2, 0, 0.5, 0.999)
        self.assertAlmostEqual(wait, np.log(2) / 2)
        self.assertEqual(step, 1)
        with self.assertRaises(ValueError):
            sample_jump(0, 0, 0.5, 0.5)
