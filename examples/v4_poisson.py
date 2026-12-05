"""v4: dynamical field — 55 (=F9) masses on golden spiral, Poisson solve."""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter
from fraymus import ALPHA, k2_grid, make_rho, solve_poisson, curvature

N, L = 256, 20.0
g = np.linspace(-L / 2, L / 2, N, endpoint=False)
X, Y = np.meshgrid(g, g)
dg = g[1] - g[0]
N_MASS, SIGMA, C, KAPPA = 55, 0.55, 2.6, 0.9
K2 = k2_grid(N, dg)


def spiral_density(w):
    indices = np.arange(1, N_MASS + 1)
    radii = C * np.sqrt(indices)
    angles = indices * ALPHA + w
    positions = np.column_stack((radii * np.cos(angles), radii * np.sin(angles)))
    return make_rho(X, Y, positions, SIGMA, L=L)


def solve(rho):
    u = solve_poisson(rho, K2)
    return u * KAPPA / np.max(np.abs(u))


rho0 = spiral_density(0.0)
u0 = solve(rho0)
K0 = curvature(u0, dg, periodic=True)
gb = np.sum(K0 * np.exp(2 * u0)) * dg * dg
print(f"Gauss-Bonnet: int(K dA) = {gb:.4f} (torus: ~0)")

fig = plt.figure(figsize=(16, 10))
for k, (field, cmap, title) in enumerate([
        (rho0, 'inferno', "matter rho: 55 masses on golden spiral"),
        (u0, 'viridis', "potential u: Poisson solution")]):
    ax = fig.add_subplot(2, 2, k + 1)
    fig.colorbar(ax.contourf(X, Y, field, 40, cmap=cmap), ax=ax)
    ax.set_title(title); ax.set_aspect('equal'); ax.axis('off')
ax = fig.add_subplot(2, 2, 3, projection='3d')
ax.plot_surface(X[::4, ::4], Y[::4, ::4], np.exp(2 * u0)[::4, ::4],
                cmap='viridis', linewidth=0)
ax.set_title("metric e^{2u}"); ax.set_axis_off()
ax = fig.add_subplot(2, 2, 4)
kl = np.percentile(np.abs(K0), 98)
fig.colorbar(ax.contourf(X, Y, K0, 40, cmap='RdBu_r',
                         vmin=-kl, vmax=kl), ax=ax)
ax.set_title("curvature K: sourced, not prescribed")
ax.set_aspect('equal'); ax.axis('off')
plt.tight_layout(); plt.savefig("outputs/fraymus_v4_poisson.png", dpi=150)

# w drags the source spiral; wells follow
fig2 = plt.figure(figsize=(13, 5.5))
ap, ak = fig2.add_subplot(1, 2, 1), fig2.add_subplot(1, 2, 2)
kl2 = np.percentile(np.abs(K0), 97)
NF = 72


def update(i):
    wv = ALPHA * i / NF
    u = solve(spiral_density(wv))
    Kv = curvature(u, dg, periodic=True)
    ap.clear(); ak.clear()
    ap.contourf(X, Y, u, 40, cmap='viridis', vmin=-KAPPA, vmax=KAPPA)
    ap.set_title(f"u — spiral dragged by w={wv:.2f}")
    ap.set_aspect('equal'); ap.axis('off')
    ak.contourf(X, Y, Kv, 40, cmap='RdBu_r', vmin=-kl2, vmax=kl2)
    ak.set_title("K follows the dragged sources")
    ak.set_aspect('equal'); ak.axis('off')
    return []


FuncAnimation(fig2, update, frames=NF, interval=90, blit=False).save(
    "outputs/fraymus_v4_wells.gif", PillowWriter(fps=12))
print("saved v4 outputs")
