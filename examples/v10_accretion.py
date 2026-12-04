"""v10: accretion disk around the v9 hole.

Same sourced field: u = -phi_N, lapse f = 1 - 2u, horizon at u = 0.5.
A disk of particles starts on Keplerian-ish orbits (v ~ 1/sqrt(r),
calibrated to the potential) with light dissipation -> slow inspiral.
Particles that reach the u > 0.4 freeze ring are swallowed: accreted.
Tracked: cumulative accreted fraction + instantaneous rate.
"""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter
from fraymus import k2_grid, solve_poisson, bilinear

N, L = 256, 20.0
g = np.linspace(-L / 2, L / 2, N, endpoint=False)
X, Y = np.meshgrid(g, g)
dg = g[1] - g[0]
K2 = k2_grid(N, dg)

SIGMA_SRC, U_MAX = 0.4, 1.2
rho_src = np.exp(-(X**2 + Y**2) / (2 * SIGMA_SRC**2))
phi_N = solve_poisson(rho_src, K2)
u = -phi_N * (U_MAX / np.abs(phi_N).max())
r_h = SIGMA_SRC * np.sqrt(2 * np.log(U_MAX / 0.5))
uy, ux = np.gradient(u, dg)

# particle acceleration: Newtonian limit a = -grad phi_N = grad u,
# scaled so circular-orbit speed at r=5 is ~0.9
def accel(pos, scale):
    return scale * np.stack([bilinear(ux, pos, dg, L),
                             bilinear(uy, pos, dg, L)], axis=1)


NPART = 400
rng = np.random.default_rng(3)
r0 = rng.uniform(2.0, 9.0, NPART)
th0 = rng.uniform(0, 2 * np.pi, NPART)
pos = np.stack([r0 * np.cos(th0), r0 * np.sin(th0)], axis=1)

A0 = accel(pos, 1.0)
vc = np.sqrt(np.abs(np.sum(A0 * pos, axis=1) / np.maximum(r0, 0.1)))
tang = np.stack([-pos[:, 1], pos[:, 0]], axis=1) / r0[:, None]
vel = tang * vc[:, None]
SCALE = (0.9 / np.median(vc))**2
vel = tang * (np.sqrt(np.abs(np.sum(accel(pos, SCALE) * pos, axis=1)
                                 / np.maximum(r0, 0.1))))[:, None]

DT, DRAG, NSTEPS_PER_FRAME, NF = 0.03, 0.0004, 4, 220
alive = np.ones(NPART, bool)
accreted_t, acc_count = [], [0]

fig = plt.figure(figsize=(13, 6.5))
axm = fig.add_subplot(1, 2, 1)
axr = fig.add_subplot(1, 2, 2)
th_c = np.linspace(0, 2 * np.pi, 200)


def update(i):
    global vel, pos
    for _ in range(NSTEPS_PER_FRAME):
        acc = accel(pos, SCALE)
        vel[alive] = (vel[alive] + acc[alive] * DT) * (1 - DRAG)
        pos[alive] += vel[alive] * DT
        u_at = bilinear(u, pos, dg, L)
        swallowed = alive & (u_at > 0.4)
        alive[swallowed] = False
        acc_count.append(swallowed.sum())
        accreted_t.append(NPART - alive.sum())

    axm.clear(); axr.clear()
    axm.contourf(X, Y, u, 50, cmap='inferno')
    axm.plot(r_h * np.cos(th_c), r_h * np.sin(th_c), 'w--', lw=1.5)
    axm.plot(pos[alive, 0], pos[alive, 1], '.', color='cyan', ms=2)
    axm.plot(pos[~alive, 0], pos[~alive, 1], '.', color='red', ms=2)
    axm.set(xlim=(-10, 10), ylim=(-10, 10), aspect='equal',
            title=f"accretion disk, t={i * NSTEPS_PER_FRAME * DT:.1f} "
                  f"— {alive.sum()} alive, {NPART - alive.sum()} swallowed")
    axm.axis('off')
    axr.plot(np.cumsum(acc_count) / NPART * 100, color='darkred')
    axr.set(xlabel="step", ylabel="% accreted",
            title="cumulative accretion into the hole")
    axr.set_ylim(0, 100); axr.grid(alpha=0.3)
    return []


FuncAnimation(fig, update, frames=NF, interval=50, blit=False).save(
    "outputs/fraymus_v10_accretion.gif", PillowWriter(fps=18))
print(f"saved; accreted {NPART - alive.sum()}/{NPART}")
