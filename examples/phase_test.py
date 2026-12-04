"""phi-as-phase test + combined (t,w) coupled sweep, 4 panels."""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter
from fraymus import PHI

x = np.linspace(-10, 10, 100)
X, Y = np.meshgrid(x, np.linspace(-10, 10, 100))


def coupled(x, y, z, t, w):
    base = np.sin(x * PHI) * np.cos(y * PHI)
    wave = np.sin(x * PHI + w * PHI) * np.cos(y * PHI - w * PHI / 2)
    return base + np.tanh(z / PHI) * np.exp(-t / PHI) * wave


def phi_as_phase(x, y, p):
    return np.sin(x + p) * np.cos(y - p / 2)


NF, Z_F, T_MAX = 72, 3.0, 8.0
W_MAX, P_MAX = 2 * np.pi / PHI, 2 * np.pi

fig = plt.figure(figsize=(13, 10))
ac, acl, ap, ar = (fig.add_subplot(2, 2, k) for k in range(1, 5))
F0 = coupled(X, Y, Z_F, 0, 0)
ac.contourf(X, Y, F0, 24, cmap='viridis', vmin=F0.min(), vmax=F0.max())
line, = acl.plot(x, coupled(x, 0, Z_F, 0, 0), color='darkgreen')
acl.set(xlim=(-10, 10), ylim=(F0.min(), F0.max())); acl.grid(alpha=0.3)
ap.contourf(X, Y, phi_as_phase(X, Y, 0), 24, cmap='plasma', vmin=-1, vmax=1)

p_all = np.linspace(0, P_MAX, 400)
resp = phi_as_phase(1.7, 2.3, p_all)
ar.plot(p_all, resp, color='darkred')
marker, = ar.plot([0], [resp[0]], 'o', color='gold', mec='k', ms=9)
ar.axvline(PHI, color='purple', ls=':', label=f'phi={PHI:.3f} rad')
ar.set(xlim=(0, P_MAX), ylim=(-1.1, 1.1), xlabel="phase p (rad)",
       ylabel="probe", title="probe response: sinusoidal -> phi is a phase")
ar.legend(fontsize=8); ar.grid(alpha=0.3)
plt.tight_layout()


def update(i):
    fr = i / (NF - 1)
    w, t, p = W_MAX * fr, T_MAX * fr, P_MAX * fr
    ac.clear(); ap.clear()
    ac.contourf(X, Y, coupled(X, Y, Z_F, t, w), 24, cmap='viridis',
                vmin=F0.min(), vmax=F0.max())
    ac.set_title(f"coupled: w={w:.2f}, t={t:.2f}")
    line.set_ydata(coupled(x, 0, Z_F, t, w))
    ap.contourf(X, Y, phi_as_phase(X, Y, p), 24, cmap='plasma', vmin=-1, vmax=1)
    ap.set_title(f"phi as phase: p={p:.2f}")
    marker.set_data([p], [phi_as_phase(1.7, 2.3, p)])
    return line, marker


FuncAnimation(fig, update, frames=NF, interval=90, blit=False).save(
    "outputs/fraymus_phase_test.gif", PillowWriter(fps=12))
print("saved fraymus_phase_test.gif")
