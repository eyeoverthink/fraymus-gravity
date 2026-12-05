from unittest import TestCase
from unittest.mock import patch

import matplotlib.pyplot as plt
import numpy as np
from numpy.testing import assert_allclose

from examples import v5_dynamics, v6_jeans, v12_schwarzschild
from fraymus import curvature, k2_grid, make_rho, periodic_gradient, solve_poisson


class PeriodicNumericsTests(TestCase):
    def setUp(self):
        self.grid = np.linspace(-np.pi, np.pi, 64, endpoint=False)
        self.dx = self.grid[1] - self.grid[0]
        self.x, self.y = np.meshgrid(self.grid, self.grid)
        self.k2 = k2_grid(len(self.grid), self.dx)

    def test_constant_source_is_projected_out(self):
        potential = solve_poisson(np.full_like(self.x, 3.0), self.k2)
        assert_allclose(potential, 0.0, atol=1e-14)

    def test_periodic_poisson_solution_preserves_nonzero_modes(self):
        x_mode = np.cos(2 * self.x)
        y_mode = 0.3 * np.sin(3 * self.y)
        potential = solve_poisson(7 + x_mode + y_mode, self.k2, kappa=2.5)
        assert_allclose(potential, -2.5 * (x_mode / 4 + y_mode / 9), atol=3e-14)
        self.assertAlmostEqual(float(potential.mean()), 0.0, places=14)

    def test_curvature_uses_both_unmixed_second_derivatives(self):
        field = 0.02 * self.x**2 + 0.04 * self.y**2
        expected = -0.12 * np.exp(-2 * field)
        assert_allclose(curvature(field, self.dx)[2:-2, 2:-2],
                        expected[2:-2, 2:-2], atol=2e-14)

    def test_periodic_curvature_wraps_the_grid_edges(self):
        field = 0.03 * np.sin(self.x) + 0.02 * np.cos(2 * self.y)
        expected = np.exp(-2 * field) * (
            0.03 * np.sin(self.x) * 4 * np.sin(self.dx / 2)**2
            + 0.02 * np.cos(2 * self.y) * 4 * np.sin(self.dx)**2
        ) / self.dx**2
        assert_allclose(curvature(field, self.dx, periodic=True), expected, atol=1e-13)

    def test_periodic_gradient_wraps_and_keeps_axis_order(self):
        field = np.sin(self.x) + 0.2 * np.cos(2 * self.y)
        dy, dx = periodic_gradient(field, self.dx)
        assert_allclose(dx, np.cos(self.x) * np.sin(self.dx) / self.dx, atol=1e-14)
        assert_allclose(dy, -0.2 * np.sin(2 * self.y) * np.sin(2 * self.dx) / self.dx, atol=1e-14)

    def test_periodic_density_is_invariant_to_box_translations(self):
        period = 2 * np.pi
        positions = np.array([[np.pi - 0.1, 0], [-0.7, -np.pi + 0.1]])
        density = make_rho(self.x, self.y, positions, sigma=0.2, L=period)
        shifted = positions + [[period, -2 * period], [-period, period]]
        assert_allclose(make_rho(self.x, self.y, shifted, sigma=0.2, L=period),
                        density, atol=2e-14)
        self.assertAlmostEqual(density[32, 0], np.exp(-0.1**2 / (2 * 0.2**2)))
        nonperiodic = make_rho(self.x, self.y, positions, sigma=0.2)
        self.assertLess(nonperiodic[32, 0], 1e-6)


class SchwarzschildTests(TestCase):
    def test_launch_correction_uses_the_radius_of_each_ray(self):
        offsets = np.array([0.0, 1.0, 4.2])
        radius = np.sqrt(v12_schwarzschild.LAUNCH_DISTANCE**2 + offsets**2)
        ratio = v12_schwarzschild.M / (2 * radius)
        assert_allclose(v12_schwarzschild.impact_at_infinity(offsets),
                        offsets * (1 + ratio)**3 / (1 - ratio), atol=1e-14)

    def test_refined_bracket_contains_analytic_capture_threshold(self):
        offsets = np.linspace(3.0, 6.5, 36)
        target = 3 * np.sqrt(3) * v12_schwarzschild.M
        for dt in (0.03, 0.015):
            with self.subTest(dt=dt):
                _, captured = v12_schwarzschild.run_beam(
                    offsets, nsteps=round(60 / dt), dt=dt)
                lower, upper = v12_schwarzschild.capture_bracket(offsets, captured, dt=dt)
                self.assertLess(lower, target)
                self.assertGreater(upper, target)
                self.assertLess(upper - lower, 0.003 * v12_schwarzschild.M)


class ParticleExperimentsTests(TestCase):
    def test_frame_grouping_leaves_the_integration_unchanged(self):
        snapshots, energies = v5_dynamics.simulate(frames=2, substeps=3)
        regrouped, regrouped_energies = v5_dynamics.simulate(frames=3, substeps=2)
        self.assertEqual(energies.shape, (6, 2))
        assert_allclose(energies, regrouped_energies)
        assert_allclose(snapshots[-1][0], regrouped[-1][0])
        assert_allclose(snapshots[-1][1], regrouped[-1][1])

        snapshots = v6_jeans.simulate(frames=2, substeps=3)
        regrouped = v6_jeans.simulate(frames=3, substeps=2)
        for field, comparison in zip(snapshots[-1], regrouped[-1]):
            assert_allclose(field, comparison)

    def test_renderer_can_repeat_a_frame_after_a_later_one(self):
        for experiment in (v5_dynamics, v6_jeans):
            with self.subTest(experiment=experiment.__name__):
                snapshots = experiment.simulate(frames=2)
                with (
                    patch.object(experiment, "simulate", return_value=snapshots) as integration,
                    patch.object(experiment, "FuncAnimation") as animation,
                    patch("builtins.print"),
                ):
                    experiment.main()
                    integration.assert_called_once_with()
                    figure, draw = animation.call_args.args
                    self.addCleanup(plt.close, figure)
                    particle_axis = figure.axes[0]
                    draw(0)
                    first_title = particle_axis.get_title()
                    if experiment is v5_dynamics:
                        first_positions = particle_axis.lines[0].get_xydata().copy()
                    else:
                        first_positions = particle_axis.collections[0].get_offsets().copy()
                    draw(1)
                    self.assertNotEqual(particle_axis.get_title(), first_title)
                    draw(0)
                    self.assertEqual(particle_axis.get_title(), first_title)
                    if experiment is v5_dynamics:
                        positions = particle_axis.lines[0].get_xydata()
                    else:
                        positions = particle_axis.collections[0].get_offsets()
                    assert_allclose(positions, first_positions)
                    integration.assert_called_once_with()
