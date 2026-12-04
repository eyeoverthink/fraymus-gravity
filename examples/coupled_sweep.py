"""Coupled phase model: w sweeps a full phase period -> pattern translates."""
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


Z_F, T_F, NF = 3.0, 0.5, 72
W_MAX = 2 * np.pi / PHI
allw = np.linspace(0, W_MAX, 9)
vmin = min(coupled(X, Y, Z_F, T_F, w).min() for w in allw)
vmax = max(coupled(X, Y, Z_F, T_F, w).max() for w in allw)

fig, (am, al) = plt.subplots(1, 2, figsize=(13, 5.5))
am.contourf(X, Y, coupled(X, Y, Z_F, T_F, 0), 24, cmap='viridis',
            vmin=vmin, vmax=vmax)
line, = al.plot(x, coupled(x, 0, Z_F, T_F, 0), color='darkgreen')
al.plot(x, np.sin(x * PHI), color='gray', ls='--', alpha=0.6)
al.set(xlim=(-10, 10), ylim=(vmin, vmax)); al.grid(alpha=0.3)
plt.tight_layout()


def update(i):
    w = W_MAX * i / (NF - 1)
    am.clear()
    am.contourf(X, Y, coupled(X, Y, Z_F, T_F, w), 24, cmap='viridis',
                vmin=vmin, vmax=vmax)
    am.set_title(f"coupled: w={w:.2f}")
    line.set_ydata(coupled(x, 0, Z_F, T_F, w))
    return line,


FuncAnimation(fig, update, frames=NF, interval=80, blit=False).save(
    "outputs/fraymus_coupled_w_sweep.gif", PillowWriter(fps=14))
print("saved fraymus_coupled_w_sweep.gif")
