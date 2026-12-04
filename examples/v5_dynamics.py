"""v5: coupled loop — matter moves under the geometry it sources."""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter
from fraymus import ALPHA, k2_grid, solve_poisson, curvature, bilinear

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
pos = np.stack([r0 * np.cos(a0), r0 * np.sin(a0)], axis=1)
pos += rng.normal(0, 0.15, pos.shape)
tang = np.stack([-np.sin(a0), np.cos(a0)], axis=1)
vel = tang * (2.2 / np.sqrt(r0))[:, None]


def make_rho(pos):
    rho = np.zeros((N, N))
    px = np.mod(pos[:, 0] + L / 2, L) - L / 2
    py = np.mod(pos[:, 1] + L / 2, L) - L / 2
    for x, y in zip(px, py):
        rho += np.exp(-(((X - x) ** 2 + (Y - y) ** 2) / (2 * SIGMA**2)))
    return rho


kappa = 0.6 / np.max(np.abs(solve_poisson(make_rho(pos), K2)))
energies = []


def step(pos, vel):
    rho = make_rho(pos)
    u = solve_poisson(rho, K2, kappa)
    uy, ux = np.gradient(u, dg)
    acc = np.stack([-bilinear(ux, pos, dg, L),
                    -bilinear(uy, pos, dg, L)], axis=1)
    vel = (vel + acc * DT) * DAMP
    pos = np.mod(pos + vel * DT + L / 2, L) - L / 2
    energies.append((0.5 * np.sum(vel**2), 0.5 * np.sum(rho * u) * dg * dg))
    return pos, vel, u


fig = plt.figure(figsize=(14, 8))
axu, axk, axe = (fig.add_subplot(2, 2, 1), fig.add_subplot(2, 2, 2),
                 fig.add_subplot(2, 1, 2))
u_i = solve_poisson(make_rho(pos), K2, kappa)
klim = np.percentile(np.abs(curvature(u_i, dg)), 97)
dots, = axu.plot([], [], 'w.', ms=3)
plt.tight_layout()


def update(i):
    global pos, vel
    for _ in range(SUBSTEPS):
        pos, vel, u = step(pos, vel)
    Kv = curvature(u, dg)
    axu.clear(); axk.clear(); axe.clear()
    axu.contourf(X, Y, u, 40, cmap='viridis', vmin=-0.6, vmax=0.1)
    axu.plot(pos[:, 0], pos[:, 1], 'w.', ms=3)
    axu.set(xlim=(-10, 10), ylim=(-10, 10),
            title=f"u + masses — step {i * SUBSTEPS}")
    axu.set_aspect('equal'); axu.axis('off')
    axk.contourf(X, Y, Kv, 40, cmap='RdBu_r', vmin=-klim, vmax=klim)
    axk.set_title("curvature K"); axk.set_aspect('equal'); axk.axis('off')
    e = np.array(energies)
    axe.plot(e[:, 0], lw=0.9, label='T')
    axe.plot(e[:, 1], lw=0.9, label='W')
    axe.plot(e.sum(1), color='k', lw=1.2, label='E')
    axe.legend(fontsize=8); axe.grid(alpha=0.3)
    axe.set(xlabel="step", ylabel="energy")
    return []


FuncAnimation(fig, update, frames=NF, interval=60, blit=False).save(
    "outputs/fraymus_v5_dynamics.gif", PillowWriter(fps=16))
print(f"saved; final T={energies[-1][0]:.3f} W={energies[-1][1]:.3f}")
