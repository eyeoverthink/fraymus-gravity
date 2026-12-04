"""v9: horizon formation — lapse g00 collapses, rays freeze.

v8's null result (0/40 captured) was correct: a smooth conformal bump
scatters but can't trap.  What's missing is the TIME part of the metric.

    ds^2 = -f dt^2 + e^{2u} dx^2,   f = 1 - 2u   (Schwarzschild-like lapse)

u > 0.5  ->  f < 0  ->  inside the horizon.  The horizon surface sits at
u = 0.5.  Light obeys Fermat's principle with n = e^u / sqrt(f): n -> inf
at the horizon, so coordinate speed -> 0 — rays FREEZE (the 'frozen star'
view: nothing crosses in finite coordinate time).  A ray that reaches
u = 0.5 is captured.

GR/Schwarzschild predicts capture cross-section b_crit ~ 2.6 r_s.
Measured here as max captured impact parameter / horizon radius.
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

# deep, compact source -> u crosses 0.5 -> horizon forms
SIGMA_SRC = 0.4
rho = np.exp(-(X**2 + Y**2) / (2 * SIGMA_SRC**2))
phi_N = solve_poisson(rho, K2)
U_MAX = 1.2
u = -phi_N * (U_MAX / np.abs(phi_N).max())

f = 1 - 2 * u
r_h = SIGMA_SRC * np.sqrt(2 * np.log(U_MAX / 0.5))
print(f"horizon radius r_h ~ {r_h:.3f}  (u = 0.5 contour)")

# grad ln n = grad u - grad f / (2f) = grad u * (1 + 1/f), f clamped > 0.02
f_cl = np.clip(f, 0.02, None)
uy, ux = np.gradient(u, dg)
gx = ux * (1 + 1 / f_cl)
gy = uy * (1 + 1 / f_cl)


def rhs(s):
    pos, vel = s[:, :2], s[:, 2:]
    lx = bilinear(gx, pos, dg, L)
    ly = bilinear(gy, pos, dg, L)
    vg = vel[:, 0] * lx + vel[:, 1] * ly
    ax = lx - vg * vel[:, 0]
    ay = ly - vg * vel[:, 1]
    return np.stack([vel[:, 0], vel[:, 1], ax, ay], axis=1)


def rk4(s, dt):
    k1 = rhs(s); k2 = rhs(s + dt * k1 / 2)
    k3 = rhs(s + dt * k2 / 2); k4 = rhs(s + dt * k3)
    return s + dt * (k1 + 2 * k2 + 2 * k3 + k4) / 6


NB = 44
b_all = np.linspace(0.02, 8.0, NB)
s = np.zeros((NB, 4))
s[:, 0], s[:, 1], s[:, 2] = -9.0, b_all, 1.0
NSTEPS, DT = 1400, 0.05
hist = np.zeros((NB, NSTEPS, 2))
captured = np.zeros(NB, bool)
cap_step = np.full(NB, NSTEPS)
u_field = u

for k in range(NSTEPS):
    step = rk4(s, DT)
    bad = ~np.isfinite(step).all(axis=1)
    step[bad] = s[bad]                    # overflowed: hold at last good pos
    step[captured] = s[captured]          # frozen: captured rays never advance
    u_at = bilinear(u_field, step[:, :2], dg, L)
    inside = u_at > 0.35                  # freeze before the 1/f divergence
    newly = inside & ~captured
    captured |= inside
    cap_step[newly] = k
    s = step
    hist[:, k] = s[:, :2]

b_crit = b_all[captured].max() if captured.any() else 0.0
print(f"captured: {captured.sum()}/{NB},  b_crit ~ {b_crit:.3f},  "
      f"b_crit/r_h = {b_crit / r_h:.2f}  (Schwarzschild: ~2.6)")

# ---------- figure ----------
fig, ax = plt.subplots(figsize=(10, 10))
ax.contourf(X, Y, u, 50, cmap='inferno')
th_c = np.linspace(0, 2 * np.pi, 200)
ax.plot(r_h * np.cos(th_c), r_h * np.sin(th_c), 'w--', lw=1.5,
        label=f'horizon r_h={r_h:.2f}')
for k in range(NB):
    col = 'red' if captured[k] else 'cyan'
    ax.plot(hist[k, :, 0], hist[k, :, 1], lw=0.6, color=col, alpha=0.7)
ax.set(xlim=(-10, 10), ylim=(-10, 10), aspect='equal',
       title=f"v9 horizon: {captured.sum()}/{NB} captured, "
             f"b_crit/r_h = {b_crit / r_h:.2f}")
ax.legend(loc='upper right'); ax.axis('off')
plt.tight_layout()
plt.savefig("outputs/fraymus_v9_horizon.png", dpi=150)
print("saved fraymus_v9_horizon.png")

# ---------- animation: rays approaching, red pile-up at horizon ----------
fig2, ax2 = plt.subplots(figsize=(8, 8))
ax2.contourf(X, Y, u, 50, cmap='inferno')
ax2.plot(r_h * np.cos(th_c), r_h * np.sin(th_c), 'w--', lw=1.5)
ax2.set(xlim=(-6, 6), ylim=(-6, 6), aspect='equal')
ax2.axis('off')
FR = NSTEPS // 20


def update(i):
    k = min(i * 20, NSTEPS - 1)
    ax2.clear()
    ax2.contourf(X, Y, u, 50, cmap='inferno')
    ax2.plot(r_h * np.cos(th_c), r_h * np.sin(th_c), 'w--', lw=1.5)
    for m in range(NB):
        col = 'red' if captured[m] and k > cap_step[m] - 400 else 'cyan'
        ax2.plot(hist[m, :k, 0], hist[m, :k, 1], lw=0.5, color=col, alpha=0.7)
    ax2.set(xlim=(-6, 6), ylim=(-6, 6), aspect='equal',
            title=f"rays falling in — step {k}")
    ax2.axis('off')
    return []


FuncAnimation(fig2, update, frames=FR, interval=60, blit=False).save(
    "outputs/fraymus_v9_horizon.gif", PillowWriter(fps=15))
print("saved fraymus_v9_horizon.gif")
