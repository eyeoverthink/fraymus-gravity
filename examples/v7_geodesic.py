"""v7: null geodesics through the sourced metric — relativistic lensing.

Spacetime ds^2 = -e^{2 Phi} dt^2 + e^{2U} dx^2, Phi = -u, U = u, where
u = -phi_N (positive bump at mass; Poisson gives phi_N < 0 wells).
By Fermat's principle light follows refractive index n = e^{U-Phi}
= e^{2u}, i.e. the ray equation  r'' = 2 grad u - 2 (r' . grad u) r'
(with |r'| ~ 1).  The extra factor vs the naive Newtonian ray
r'' = grad u is the famous 1919 factor-of-2: null deflection
alpha = 2 * integral(d_perp u dl), Newtonian alpha_N = integral(d_perp u dl).
Measured here as alpha(b) for a parallel beam, both integrators.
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

# --- source: one mass, weak field (u<<1) so alpha(b) is clean ---
rho = np.exp(-((X**2 + Y**2) / (2 * 1.0**2)))
phi_N = solve_poisson(rho, K2)
u = -phi_N * (0.12 / np.abs(phi_N).max())   # u>0 bump, peak ~0.12

uy, ux = np.gradient(u, dg)


def grad_u(pos):
    return np.stack([bilinear(ux, pos, dg, L),
                     bilinear(uy, pos, dg, L)], axis=1)


def rhs(state, mode):
    pos, vel = state[:, :2], state[:, 2:]
    gu = grad_u(pos)
    v2 = np.sum(vel**2, axis=1, keepdims=True)
    vg = np.sum(vel * gu, axis=1, keepdims=True)
    if mode == 'geodesic':                 # null ray, n = e^{2u}
        acc = 2 * gu - 2 * vg * vel
    else:                                  # 'newton': a = grad u = -grad phi_N
        acc = gu
    return np.concatenate([vel, acc], axis=1)


def rk4(state, mode, dt):
    k1 = rhs(state, mode)
    k2 = rhs(state + dt * k1 / 2, mode)
    k3 = rhs(state + dt * k2 / 2, mode)
    k4 = rhs(state + dt * k3, mode)
    return state + dt * (k1 + 2 * k2 + 2 * k3 + k4) / 6


# --- ray bundle: parallel beam from the left ---
NB = 36
b_all = np.linspace(-8.5, 8.5, NB)
V0 = 1.0                                  # ray speed ~ c = 1
DT, NSTEPS = 0.05, 500

trajs = {'geodesic': [], 'newton': []}
defl = {'geodesic': np.zeros(NB), 'newton': np.zeros(NB)}

for mode in trajs:
    s = np.zeros((NB, 4))
    s[:, 0], s[:, 1], s[:, 2] = -9.0, b_all, V0
    hist = np.zeros((NB, NSTEPS, 2))
    for k in range(NSTEPS):
        s = rk4(s, mode, DT)
        hist[:, k] = s[:, :2]
    trajs[mode] = hist
    defl[mode] = np.arctan2(s[:, 3], s[:, 2])   # final angle vs +x axis

# ---------- static figure ----------
fig = plt.figure(figsize=(16, 5.5))
ax1 = fig.add_subplot(1, 3, 1)
ax1.contourf(X, Y, u, 40, cmap='viridis')
for k in range(NB):
    ax1.plot(trajs['geodesic'][k, :, 0], trajs['geodesic'][k, :, 1],
             color='gold', lw=0.5, alpha=0.7)
ax1.set(xlim=(-10, 10), ylim=(-10, 10), title="geodesic rays (GR)")
ax1.set_aspect('equal'); ax1.axis('off')

ax2 = fig.add_subplot(1, 3, 2)
ax2.contourf(X, Y, u, 40, cmap='viridis')
for k in range(NB):
    ax2.plot(trajs['newton'][k, :, 0], trajs['newton'][k, :, 1],
             color='lightblue', lw=0.5, alpha=0.7)
ax2.set(xlim=(-10, 10), ylim=(-10, 10), title="newtonian rays (a=grad u)")
ax2.set_aspect('equal'); ax2.axis('off')

ax3 = fig.add_subplot(1, 3, 3)
m = (np.abs(b_all) > 3.0) & (np.abs(b_all) < 8)   # weak-field band
ax3.plot(np.abs(b_all), np.abs(defl['geodesic']), 'o', ms=4,
         color='gold', label='geodesic')
ax3.plot(np.abs(b_all), np.abs(defl['newton']), 's', ms=4,
         color='steelblue', label='newton')
ratio = np.abs(defl['geodesic'][m]) / np.abs(defl['newton'][m])
ax3.plot(np.abs(b_all), 2 * np.abs(defl['newton']), '--', color='gray',
         label='2 x newton (GR weak-field)')
ax3.set(xlabel="|impact parameter b|", ylabel="|deflection angle|",
        title=f"alpha(b): geodesic/newton mean ratio = {ratio.mean():.2f}")
ax3.legend(); ax3.grid(alpha=0.3)
plt.tight_layout(); plt.savefig("outputs/fraymus_v7_geodesic.png", dpi=150)
print(f"weak-field deflection ratio geo/newton = {ratio.mean():.3f}")

# ---------- animation: both beams traversing ----------
fig2, (ag, an) = plt.subplots(1, 2, figsize=(13, 6))
for ax, mode, ttl in [(ag, 'geodesic', 'geodesic (GR)'),
                      (an, 'newton', 'newton')]:
    ax.contourf(X, Y, u, 40, cmap='viridis')
    ax.set(xlim=(-10, 10), ylim=(-10, 10), title=ttl)
    ax.set_aspect('equal'); ax.axis('off')
lg, = ag.plot([], [], 'o', color='gold', ms=3)
ln, = an.plot([], [], 'o', color='lightblue', ms=3)
plt.tight_layout()
FR = NSTEPS // 6


def update(i):
    k = min(i * 6, NSTEPS - 1)
    lg.set_data(trajs['geodesic'][:, k, 0], trajs['geodesic'][:, k, 1])
    ln.set_data(trajs['newton'][:, k, 0], trajs['newton'][:, k, 1])
    return lg, ln


FuncAnimation(fig2, update, frames=FR, interval=40, blit=False).save(
    "outputs/fraymus_v7_lensing.gif", PillowWriter(fps=25))
print("saved fraymus_v7_geodesic.png + fraymus_v7_lensing.gif")
