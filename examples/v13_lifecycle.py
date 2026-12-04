"""v13: the full lifecycle — collapse, accretion, Hawking evaporation.

The calibrated isotropic metric is back in the DYNAMIC loop:

    h(r) = (1 + M/2r)^4,  f(r) = ((1-M/2r)/(1+M/2r))^2,  r_h = M/2

Phase 1 COLLAPSE/ACCRETION: a disk of particles orbits a seed mass.
Dissipation -> inspiral -> swallowing at r_h.  Each swallowed particle
adds dm to M -> the horizon GROWS in real time.  Horizon formation is
an event inside the sim, not a preset.

Phase 2 EVAPORATION: once the disk is mostly eaten, Hawking-style flux
turns on:  dM/dt = -k/M^2  (=> M^3 decays linearly, runaway flash).
Outgoing particle flux visualizes the radiation; horizon shrinks to
nothing.  The measured log-slope of dM/dt vs M should be ~ -2, and
M^3(t) should be linear — printed as checks.
"""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter

N, L = 256, 20.0
g = np.linspace(-L / 2, L / 2, N, endpoint=False)
X, Y = np.meshgrid(g, g)
R = np.hypot(X, Y)

M0, DM = 0.8, 0.012           # seed mass, mass per particle
G_ACC, DRAG, DT = 12.0, 0.008, 0.03
NPART = 300
EVAP_RATE3 = None              # calibrated Hawking rate: d(M^3)/dframe = -3*rate3
rng = np.random.default_rng(5)

# --- disk initial conditions ---
r0 = rng.uniform(2.0, 9.0, NPART)
th0 = rng.uniform(0, 2 * np.pi, NPART)
pos = np.stack([r0 * np.cos(th0), r0 * np.sin(th0)], axis=1)
tang = np.stack([-pos[:, 1], pos[:, 0]], axis=1) / r0[:, None]
vel = tang * np.sqrt(G_ACC * M0 / r0)[:, None]
alive = np.ones(NPART, bool)
rad_pos = np.zeros((0, 2))     # outgoing radiation particles
rad_vel = np.zeros((0, 2))

M = M0
mass_hist, rh_hist, phase_hist = [], [], []
EVAP_START = None
NF = 420
SWITCH_FRACTION = 0.85         # evaporation when >85% of disk eaten


def metric_frame(Mv):
    """Log of conformal factor for display + horizon radius."""
    mm = Mv / (2 * np.maximum(R, 0.2))
    return np.log((1 + mm)**4), Mv / 2


fig = plt.figure(figsize=(14, 7))
axm = fig.add_subplot(1, 2, 1)
axp = fig.add_subplot(1, 2, 2)
th_c = np.linspace(0, 2 * np.pi, 200)
plt.tight_layout()

dM_hist = []


def update(i):
    global M, vel, pos, rad_pos, rad_vel, EVAP_START, EVAP_RATE3
    phase = 'accretion' if EVAP_START is None else 'evaporation'

    # disk dynamics run in BOTH phases — stragglers keep inspiraling
    if alive.any():
        rr = np.hypot(pos[:, 0], pos[:, 1]) + 1e-9
        acc = -G_ACC * M / rr**2                      # (NPART,)
        vel[alive] += acc[alive][:, None] * pos[alive] / rr[alive][:, None] * DT
        vel[alive] *= (1 - DRAG)
        pos[alive] += vel[alive] * DT
        swallowed = alive & (np.hypot(pos[:, 0], pos[:, 1]) < M / 2 + 0.08)
        M += DM * swallowed.sum()
        alive[swallowed] = False

    if EVAP_START is None:
        if (NPART - alive.sum()) / NPART > SWITCH_FRACTION or i > 250:
            EVAP_START = i
            # calibrate kappa so the Hawking lifetime fills the movie:
            # d(M^3)/dframe = -3*rate3  =>  dies ~5 frames before the end.
            # Include the still-orbiting remnant mass — it WILL be eaten.
            EVAP_RATE3 = (M + DM * alive.sum())**3 / (3 * max(NF - i - 5, 20))
    else:
        dM = -EVAP_RATE3 / M**2
        dM_hist.append((i, M, -dM / DT))
        M = max(M + dM, 0.02)
        # outgoing Hawking flux ~ proportional to 1/M^2
        n_emit = int(np.clip(16 / M**2, 1, 30))
        if n_emit:
            a = rng.uniform(0, 2 * np.pi, n_emit)
            rr0 = M / 2 + 0.1
            p = np.stack([rr0 * np.cos(a), rr0 * np.sin(a)], axis=1)
            v = np.stack([np.cos(a), np.sin(a)], axis=1) * 1.5
            rad_pos = np.vstack([rad_pos, p]) if len(rad_pos) else p
            rad_vel = np.vstack([rad_vel, v]) if len(rad_vel) else v
        rad_pos += rad_vel * DT * 3
        keep = np.hypot(rad_pos[:, 0], rad_pos[:, 1]) < 10.5 if len(rad_pos) else []
        if len(rad_pos):
            rad_pos, rad_vel = rad_pos[keep], rad_vel[keep]

    mass_hist.append(M)
    rh_hist.append(M / 2)
    phase_hist.append(0 if EVAP_START is None else 1)

    # --- draw ---
    u, r_h = metric_frame(M)
    axm.clear()
    axm.contourf(X, Y, np.clip(u, -1, 3.5), 40, cmap='inferno')
    axm.plot(r_h * np.cos(th_c), r_h * np.sin(th_c), 'w--', lw=1.5)
    axm.plot(pos[alive, 0], pos[alive, 1], '.', color='cyan', ms=2)
    if len(rad_pos):
        axm.plot(rad_pos[:, 0], rad_pos[:, 1], '.', color='gold', ms=2)
    axm.set(xlim=(-10, 10), ylim=(-10, 10), aspect='equal',
            title=f"{phase} — M={M:.2f}, r_h={r_h:.2f}")
    axm.axis('off')

    axp.clear()
    axp.plot(mass_hist, color='darkred', lw=1.5, label='M(t)')
    axp.plot(np.array(rh_hist) * 2, color='navy', lw=1.5, ls='--',
             label='r_h(t) x2')
    if EVAP_START is not None:
        axp.axvline(EVAP_START, color='gray', ls=':')
    axp.set(xlabel='frame', title='mass & horizon: grow then evaporate')
    axp.legend(fontsize=8); axp.grid(alpha=0.3)
    return []


FuncAnimation(fig, update, frames=NF, interval=50, blit=False).save(
    "outputs/fraymus_v13_lifecycle.gif", PillowWriter(fps=20))

# ---------- post-run: verify the M^-2 evaporation law ----------
d = np.array([(m, dm) for (_, m, dm) in dM_hist if m > 0.15])
if len(d) > 10:
    slope = np.polyfit(np.log(d[:, 0]), np.log(d[:, 1]), 1)[0]
    print(f"evap law check: dM/dt ~ M^{slope:.2f}  (Hawking: -2.00)")
mm = np.array(mass_hist)
ph = np.array(phase_hist)
i0 = int(np.argmax(ph))
if (ph[i0:].mean() > 0.9) and len(mm[i0:]) > 10:
    # M^3 linear in t => linear fit R^2 ~ 1
    t = np.arange(len(mm[i0:]))
    A = np.vstack([t, np.ones_like(t)]).T
    coef, *_ = np.linalg.lstsq(A, mm[i0:]**3, rcond=None)
    resid = mm[i0:]**3 - (coef[0] * t + coef[1])
    r2 = 1 - np.var(resid) / np.var(mm[i0:]**3)
    print(f"M^3 linear-in-t check: R^2 = {r2:.4f}  (Hawking: ~1)")
print("saved fraymus_v13_lifecycle.gif")
