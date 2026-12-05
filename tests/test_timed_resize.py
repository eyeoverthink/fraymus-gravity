from unittest import TestCase

import numpy as np
from numpy.testing import assert_allclose, assert_array_equal

from examples.v46_reservoir import TEMPERATURE, WIDTHS, biased_reservoirs
from examples.v51_relaxed_ring import STIFFNESS
from examples.v53_live_geometry import ADVANCES, GRID, TIME, _spectrum
from examples.v54_site_loss import _growth, _loss
from fraymus.growth_front import deposition_history, grow_rings
from fraymus.live_growth import birth, initialize_ring, loss
from fraymus.reservoir_rates import canonical
from fraymus.ring_dynamics import bounded_gap_hopping
from fraymus.timed_resize import bath_factor_bounds, relax_during_hold, resize_proposal_bounds, sample_timed_jump


class TimedResizeTests(TestCase):
    def setUp(self):
        self.phases = deposition_history(13, ADVANCES[0])
        history = grow_rings(self.phases, TIME, STIFFNESS)
        self.ring = initialize_ring(history, self.phases, 12)

    def test_hold_relaxation_obeys_the_semigroup_and_preserves_the_source_clock(self):
        one = relax_during_hold(self.ring, 300, 1e-4, STIFFNESS)
        sequential = relax_during_hold(one, 700, 1e-4, STIFFNESS)
        direct = relax_during_hold(self.ring, 1000, 1e-4, STIFFNESS)
        assert_allclose(sequential.ring.coordinates, direct.ring.coordinates, rtol=0, atol=2e-15)
        self.assertLess(direct.ring.energy, self.ring.ring.energy)
        assert_array_equal(direct.birth_ranks, self.ring.birth_ranks)
        assert_array_equal(direct.deposit_ticks, self.ring.deposit_ticks)
        self.assertEqual(direct.tick, self.ring.tick)
        self.assertIs(relax_during_hold(self.ring, 1000, 0, STIFFNESS), self.ring)

    def test_bath_factors_bound_all_actual_timed_resize_channels(self):
        relaxed = relax_during_hold(self.ring, 123, 1e-4, STIFFNESS)
        source = _spectrum(relaxed, False, bounded_gap_hopping)
        weights, _ = canonical(source.energies, TEMPERATURE)
        child = birth(relaxed, self.phases, None, ADVANCES[0], TIME, STIFFNESS, GRID, running=True)
        child_spec = _spectrum(child, False, bounded_gap_hopping)
        for width in WIDTHS:
            baths = biased_reservoirs(width)
            factors = bath_factor_bounds(baths)
            reference = np.linspace(-4, 8, 12001)
            spectral = np.array([bath.strength / (1 + ((reference - bath.center) / bath.width)**2) for bath in baths])
            occupied = np.array([np.exp(-np.logaddexp(0, (reference - bath.chemical_potential) / bath.temperature))
                                 for bath in baths])
            self.assertGreaterEqual(factors[0], np.max(np.sum(spectral * occupied, axis=0)))
            self.assertGreaterEqual(factors[1], np.max(np.sum(spectral * (1 - occupied), axis=0)))
            upward, downward = resize_proposal_bounds(12, 11, 13, *factors)
            self.assertLess(_growth(relaxed, child, source, child_spec, weights, baths, False), upward)
            for slot in range(12):
                parent = loss(relaxed, TIME, STIFFNESS, slot=slot)
                assert_array_equal(parent.birth_ranks, np.delete(relaxed.birth_ranks, slot))
                parent_spec = _spectrum(parent, False, bounded_gap_hopping)
                self.assertLess(_loss(parent, relaxed, parent_spec, source, weights, baths, False), downward)
            self.assertEqual(resize_proposal_bounds(11, 11, 13, *factors)[1], 0)
            self.assertEqual(resize_proposal_bounds(13, 11, 13, *factors)[0], 0)

    def test_rejected_proposal_advances_elapsed_time_but_no_event_is_committed(self):
        class Draws:
            def __init__(self):
                self.proposals = iter(([-np.expm1(-0.2), 0.2], [-np.expm1(-0.3), 0.7]))

            def random(self, size=None):
                return next(self.proposals) if size is not None else 0.25

        proposed = []

        def evaluate(at, growth):
            proposed.append((at, growth))
            return (0 if growth else 0.5), 0.5, "target"

        time, target, attempts = sample_timed_jump(1.0, 0.5, 0.5, Draws(), evaluate)
        self.assertAlmostEqual(time, 0.5)
        self.assertEqual((target, attempts), ("target", 2))
        assert_allclose([at for at, _ in proposed], [0.2, 0.5], rtol=0, atol=1e-15)

        proposed.clear()
        time, target, attempts = sample_timed_jump(0.4, 0.5, 0.5, Draws(), evaluate)
        self.assertEqual((time, target, attempts), (0.4, None, 1))
        self.assertEqual(len(proposed), 1)
