"""Golden angle -> phyllotaxis spiral + quasicrystal + rotation GIF."""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter
from fraymus import ALPHA

n = np.arange(1, 800)
r = np.sqrt(n)
th_gold = n * ALPHA
th_rat = n * np.pi / 2

g = np.linspace(-15, 15, 400)
X, Y = np.meshgrid(g, g)


def quasicrystal(phase, n_waves=6):
    f = np.zeros_like(X)
    for j in range(n_waves):
        a = j * ALPHA
        f += np.cos(X * np.cos(a) + Y * np.sin(a) + phase)
    return f


fig, axs = plt.subplots(1, 3, figsize=(16, 5.5))
axs[0].scatter(r * np.cos(th_gold), r * np.sin(th_gold), s=3, c=n, cmap='viridis')
axs[0].set_title(f"golden angle {np.degrees(ALPHA):.1f} deg -> spiral")
axs[1].scatter(r * np.cos(th_rat), r * np.sin(th_rat), s=3, c=n, cmap='viridis')
axs[1].set_title("90 deg rational -> degenerate rays")
axs[2].contourf(X, Y, quasicrystal(0), 40, cmap='twilight')
axs[2].set_title("6 waves, golden-angle spaced")
for ax in axs:
    ax.set_aspect('equal'); ax.axis('off')
plt.tight_layout()
plt.savefig("outputs/fraymus_spiral.png", dpi=150)

fig2, ax = plt.subplots(figsize=(7, 7))
NF = 60


def update(i):
    p = 2 * np.pi * i / NF
    ax.clear()
    ax.contourf(X, Y, quasicrystal(p), 40, cmap='twilight')
    ax.set_aspect('equal'); ax.axis('off')
    ax.set_title(f"quasicrystal rotation, phase={p:.2f}")
    return []


FuncAnimation(fig2, update, frames=NF, interval=90, blit=False).save(
    "outputs/fraymus_quasicrystal_rot.gif", PillowWriter(fps=12))
print("saved spiral fig + quasicrystal gif")
