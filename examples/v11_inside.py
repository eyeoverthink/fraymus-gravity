"""v11: the view from inside — the infalling observer's closing sky.

From a position r_obs outside (then near) the horizon, launch null rays
in every direction.  Rays that reach r > 9.5 escape = directions where the
outside world is visible.  The escape cone half-angle th_c(r_obs) narrows
toward the horizon and pinches to ~0 at r_h: the 'window' of the outside
universe contracts into an ever-smaller disk overhead.

Caveat: our ray ODE tracks the ray's DIRECTION (|v| ~ 1 normalization);
the infinite time delay is real but invisible in a direction map.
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
rho = np.exp(-(X**2 + Y**2) / (2 * SIGMA_SRC**2))
phi_N = solve_poisson(rho, K2)
u = -phi_N * (U_MAX / np.abs(phi_N).max())
f = 1 - 2 * u
r_h = SIGMA_SRC * np.sqrt(2 * np.log(U_MAX / 0.5))
uy, ux = np.gradient(u, dg)
f_cl = np.clip(f, 0.02, None)
gx = ux * (1 + 1 / f_cl)          # grad ln n, n = e^u / sqrt(f)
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


NDIR = 180
dirs = np.linspace(0, 2 * np.pi, NDIR, endpoint=False)
R_LIST = np.linspace(9.0, r_h + 0.08, 60)     # approach the horizon
NSTEPS, DT = 700, 0.04

escape_map = np.zeros((len(R_LIST), NDIR))
cone = np.zeros(len(R_LIST))

for i, robs in enumerate(R_LIST):
    s = np.zeros((NDIR, 4))
    s[:, 0], s[:, 1] = robs, 0.0
    s[:, 2], s[:, 3] = np.cos(dirs), np.sin(dirs)
    frozen = np.zeros(NDIR, bool)
    for k in range(NSTEPS):
        st = rk4(s, DT)
        st[frozen] = s[frozen]
        bad = ~np.isfinite(st).all(axis=1)
        st[bad] = s[bad]
        u_at = bilinear(u, st[:, :2], dg, L)
        frozen |= (u_at > 0.35) | bad
        s = st
    rr = np.hypot(s[:, 0], s[:, 1])
    esc = rr > 9.0
    escape_map[i] = esc
    # cone half-angle: contiguous escaping directions around angle 0
    esc_roll = np.roll(esc, -np.argmin(np.abs(dirs)))
    k = 0
    while k < NDIR and esc_roll[k]:
        k += 1
    k2 = 0
    while k2 < NDIR and esc_roll[-1 - k2]:
        k2 += 1
    half = (k + k2) / 2
    cone[i] = np.degrees(half * (2 * np.pi / NDIR))

# ---------- animation: sky disk shrinks + cone angle plot ----------
fig = plt.figure(figsize=(13, 6.5))
axs = fig.add_subplot(1, 2, 1, projection='polar')
axp = fig.add_subplot(1, 2, 2)
plt.tight_layout()

axp.plot(R_LIST / r_h, cone, color='darkred')
axp.axhline(180, color='gray', ls=':')
axp.set(xlabel="r_obs / r_h", ylabel="escape cone half-angle (deg)",
        title="the window closes: theta_c -> 0 at the horizon")
axp.grid(alpha=0.3)


def update(i):
    axs.clear()
    esc = escape_map[i]
    th = dirs
    for k in range(NDIR):
        axs.plot([th[k], th[k]], [0, 1], lw=2,
                 color='gold' if esc[k] else 'navy', alpha=0.9)
    axs.set_ylim(0, 1)
    axs.set_title(f"observer sky at r={R_LIST[i]:.2f} "
                  f"(r/r_h={R_LIST[i]/r_h:.1f}) — gold = escapes")
    axs.set_yticks([])
    return []


anim = FuncAnimation(fig, update, frames=len(R_LIST), interval=120,
                     blit=False)
anim.save("outputs/fraymus_v11_inside.gif", PillowWriter(fps=9))

fig2, ax2 = plt.subplots(figsize=(8, 5))
ax2.plot(R_LIST / r_h, cone, color='darkred')
ax2.set(xlabel="r_obs / r_h", ylabel="theta_c (deg)",
        title="escape cone vs radius — pinches shut at r_h")
ax2.grid(alpha=0.3)
plt.tight_layout()
plt.savefig("outputs/fraymus_v11_cone.png", dpi=150)
print("saved fraymus_v11_inside.gif + fraymus_v11_cone.png")
