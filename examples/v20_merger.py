"""v20: binary black hole merger — inspiral, chirp, ringdown.

Two calibrated isotropic holes (v12 machinery) on an inspiral driven by
quadrupole energy loss — Peters-style  a^4 = a0^4 - 4 C t  (da/dt ~ -a^-3).
The orbital quadrupole Q ~ mu a^2 radiates at 2*omega into the v8 scalar
wave field, so the far waveform chirps up in frequency and amplitude,
then the remnant rings down with damped oscillation.

  phases:  inspiral -> merger (a < merge radius) -> ringdown
  checks:  h(t) chirps (freq & amp rise ~ omega^2 a^2 ~ a^-1),
           peak at merger, damped tail ~ QNM-like ringdown.
"""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter

# ---------- grid ----------
N, L = 128, 24.0
g = np.linspace(-L / 2, L / 2, N, endpoint=False)
X, Y = np.meshgrid(g, g)
dx = L / N

# ---------- holes ----------
M1, M2 = 1.0, 1.0
MT = M1 + M2
A0, A_MERGE = 8.0, 1.6
C_SHRINK = (A0**4 - A_MERGE**4) / (4 * 240)   # merge ~frame 240
G_ORB = 4.0
OMEGA_CAP = 0.9                              # stay subluminal

# ---------- wave field (v8 machinery) ----------
DT = 0.09
Psi = np.zeros((N, N)); Psi_old = Psi.copy()
SRC_BETA = 0.6
src = np.exp(-(X**2 + Y**2) / 0.6**2)
src /= src.max()
sponge = np.clip((np.hypot(X, Y) - 9.0) / 3.0, 0, 1)**2 * 0.35

NF = 360
T_MERGE = 240
OBS = (7, 0)

def nfield(px, py):
    """log conformal factor for two holes at +/- positions (clamped)."""
    out = np.zeros_like(X)
    for (hx, hy, Mi) in px:
        r = np.hypot(X - hx, Y - hy) + 0.15
        m = Mi / (2 * r)
        out += np.log(np.clip((1 + m) / (1 - m), 1e-3, 1e3)**4)
    return np.clip(out, 0, 4.5)

th = 0.0
a = A0
merged = False
h_obs, sep, M_hist, ph_hist = [], [], [], []

fig = plt.figure(figsize=(14, 7))
axm = fig.add_subplot(1, 2, 1)
axw = fig.add_subplot(1, 2, 2)
axw2 = axw.twinx()
th_c = np.linspace(0, 2 * np.pi, 200)


def update(i):
    global Psi, Psi_old, th, a, merged
    t = i

    if not merged:
        a = (max(A0**4 - 4 * C_SHRINK * t, A_MERGE**4))**0.25
        omega = min(np.sqrt(G_ORB * MT / a**3), OMEGA_CAP)
        th += omega * DT
        h1 = (a / 2 * np.cos(th), a / 2 * np.sin(th), M1)
        h2 = (-a / 2 * np.cos(th), -a / 2 * np.sin(th), M2)
        holes = [h1, h2]
        # quadrupole drive: Q_xx ~ mu a^2 cos(2 th) -> d2Q/dt2 ~ -4 w^2 Q
        drive = SRC_BETA * (MT / 4) * a**2 * omega**2 * np.cos(2 * th)
        phase = 'inspiral'
        if a <= A_MERGE + 1e-6:
            merged = True
            t_merge = t
    else:
        holes = [(0.0, 0.0, MT)]
        # ringdown: damped oscillation, freq ~ QNM-like ~ 1/M
        tau = t - T_MERGE
        drive = SRC_BETA * 3.0 * np.exp(-tau * DT / 2.5) * np.sin(3.0 * tau * DT)
        phase = 'ringdown'

    # wave step
    lap = (np.roll(Psi, 1, 0) + np.roll(Psi, -1, 0) +
           np.roll(Psi, 1, 1) + np.roll(Psi, -1, 1) - 4 * Psi) / dx**2
    new = 2 * Psi - Psi_old + DT**2 * (lap + drive * src)
    Psi_old = Psi
    Psi = np.nan_to_num(new * (1 - sponge))

    h_obs.append(Psi[N // 2 + int(OBS[1] / dx), N // 2 + int(OBS[0] / dx)])
    sep.append(a)
    M_hist.append(MT if merged else a)
    ph_hist.append(1 if merged else 0)

    u = nfield(holes, None)
    axm.clear()
    axm.contourf(X, Y, u, 40, cmap='inferno')
    axm.contourf(X, Y, np.clip(Psi, -0.4, 0.4), 18, cmap='RdBu', alpha=0.5)
    for (hx, hy, Mi) in holes:
        rh = Mi / 2
        axm.plot(hx + rh * np.cos(th_c), hy + rh * np.sin(th_c), 'w-', lw=1.5)
    axm.set(xlim=(-11, 11), ylim=(-11, 11), aspect='equal',
            title=f'{phase} — separation {a:.2f}')
    axm.axis('off')

    axw.clear()
    axw2.clear()
    axw.plot(h_obs, color='gold', lw=1.2, label='h(t) at observer')
    axw.axhline(0, color='gray', lw=0.5)
    axw.set(xlabel='frame', ylabel='h', title='waveform: chirp -> ringdown',
            ylim=(-1.2, 1.2))
    axw.legend(loc='upper left', fontsize=8)
    axw2.plot(sep, color='navy', ls='--', lw=1.5, label='separation a')
    axw2.set(ylabel='a', ylim=(0, 9))
    axw2.legend(loc='upper right', fontsize=8)
    axw.grid(alpha=0.3)
    return []

FuncAnimation(fig, update, frames=NF, interval=40, blit=False).save(
    "outputs/fraymus_v20_merger.gif", PillowWriter(fps=24))

# ---------- diagnostics ----------
h = np.array(h_obs)
pre = h[100:T_MERGE]; post = h[T_MERGE + 10:]
print(f"chirp check: rms h frames 50-150 = {np.abs(h[50:150]).mean():.4f}, "
      f"frames 180-238 = {np.abs(h[180:238]).mean():.4f} (should rise)")
zc = np.where(np.diff(np.sign(post[:80])) > 0)[0]
if len(zc) > 3:
    ring_period = np.diff(zc).mean()
    print(f"ringdown period ~ {ring_period:.1f} frames; "
          f"amplitude decays {np.abs(post[:20]).mean():.3f} -> {np.abs(post[60:80]).mean():.3f}")
print("saved fraymus_v20_merger.gif")
