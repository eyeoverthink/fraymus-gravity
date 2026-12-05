"""v5: coupled loop — matter moves under the geometry it sources."""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter
from fraymus import (ALPHA, bilinear, curvature, k2_grid, make_rho,
                     periodic_gradient, solve_poisson)

N, L = 192, 20.0
g = np.linspace(-L / 2, L / 2, N, endpoint=False)
X, Y = np.meshgrid(g, g)
dg = g[1] - g[0]
K2 = k2_grid(N, dg)

N_MASS, SIGMA, C = 55, 0.55, 2.6
DT, DAMP, SUBSTEPS, NF = 0.04, 0.997, 3, 180

rng = np.random.default_rng(7)
ns = np.arange(1, N_MASS + 1)
r0 = C * np.sqrt(ns)
a0 = ns * ALPHA
initial_pos = np.stack([r0 * np.cos(a0), r0 * np.sin(a0)], axis=1)
initial_pos += rng.normal(0, 0.15, initial_pos.shape)
tang = np.stack([-np.sin(a0), np.cos(a0)], axis=1)
initial_vel = tang * (2.2 / np.sqrt(r0))[:, None]


def simulate(frames=NF, substeps=SUBSTEPS):
    """Return field snapshots and one energy sample per integration step."""
    pos, vel = initial_pos, initial_vel
    rho = make_rho(X, Y, pos, SIGMA, L=L)
    u = solve_poisson(rho, K2)
    kappa = 0.6 / np.max(np.abs(u))
    u *= kappa
    snapshots, energies = [], []
    for step in range(1, frames * substeps + 1):
        uy, ux = periodic_gradient(u, dg)
        acc = -np.column_stack((bilinear(ux, pos, dg, L), bilinear(uy, pos, dg, L)))
        vel = (vel + acc * DT) * DAMP
        pos = np.mod(pos + vel * DT + L / 2, L) - L / 2
        rho = make_rho(X, Y, pos, SIGMA, L=L)
        u = solve_poisson(rho, K2, kappa)
        energies.append((0.5 * np.sum(vel**2), 0.5 * np.sum(rho * u) * dg**2))
        if step % substeps == 0:
            snapshots.append((pos, u))
    return snapshots, np.array(energies)


def main():
    snapshots, energies = simulate()
    fig = plt.figure(figsize=(14, 8))
    axu, axk, axe = (fig.add_subplot(2, 2, 1), fig.add_subplot(2, 2, 2),
                     fig.add_subplot(2, 1, 2))
    klim = np.percentile(np.abs(curvature(snapshots[0][1], dg, periodic=True)), 97)
    plt.tight_layout()

    def draw(frame):
        pos, u = snapshots[frame]
        step = (frame + 1) * SUBSTEPS
        energy = energies[:step]
        Kv = curvature(u, dg, periodic=True)
        axu.clear(); axk.clear(); axe.clear()
        axu.contourf(X, Y, u, 40, cmap='viridis', vmin=-0.6, vmax=0.6)
        axu.plot(pos[:, 0], pos[:, 1], 'w.', ms=3)
        axu.set(xlim=(-10, 10), ylim=(-10, 10), title=f"u + masses — step {step}")
        axu.set_aspect('equal'); axu.axis('off')
        axk.contourf(X, Y, Kv, 40, cmap='RdBu_r', vmin=-klim, vmax=klim)
        axk.set_title("curvature K"); axk.set_aspect('equal'); axk.axis('off')
        axe.plot(energy[:, 0], lw=0.9, label='T')
        axe.plot(energy[:, 1], lw=0.9, label='W')
        axe.plot(energy.sum(1), color='k', lw=1.2, label='E')
        axe.legend(fontsize=8); axe.grid(alpha=0.3)
        axe.set(xlabel="step", ylabel="energy")
        return []

    FuncAnimation(fig, draw, frames=len(snapshots), interval=60, blit=False).save(
        "outputs/fraymus_v5_dynamics.gif", PillowWriter(fps=16))
    print(f"saved after {len(energies)} steps; final T={energies[-1][0]:.3f} W={energies[-1][1]:.3f}")


if __name__ == '__main__':
    main()
