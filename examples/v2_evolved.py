"""v2: compact-w Fibonacci spectrum + quasi-periodicity + w-sweep GIF."""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter
from fraymus import fraymus_v1, fraymus_v2, ALPHA, FIB

g = np.linspace(-10, 10, 300)
X, Y = np.meshgrid(g, g)

# comparison grid
w_slices = [0, 0.5, 1.0]
fig, axs = plt.subplots(2, 3, figsize=(15, 9))
for j, wv in enumerate(w_slices):
    axs[0, j].contourf(X, Y, fraymus_v1(X, Y, 3, 0.5, wv), 30, cmap='viridis')
    axs[0, j].set_title(f"v1, w={wv} (constant shift)")
    axs[1, j].contourf(X, Y, fraymus_v2(X, Y, 3, 0.5, wv), 30, cmap='twilight')
    axs[1, j].set_title(f"v2, w={wv} (golden-angle rotation)")
    for ax in (axs[0, j], axs[1, j]):
        ax.set_aspect('equal'); ax.axis('off')
plt.suptitle("v2: w is a compact spiral dimension")
plt.tight_layout()
plt.savefig("outputs/fraymus_v2_comparison.png", dpi=150)

# self-overlap vs w -> recurrence ~ phi^2
w_scan = np.linspace(0, 20, 800)
ref = fraymus_v2(X, Y, 3, 0, 0).ravel()
ref = (ref - ref.mean()) / ref.std()
overlap = np.array([np.mean(ref * ((lambda f: (f - f.mean()) / f.std())
                                 (fraymus_v2(X, Y, 3, 0, wv).ravel())))
                    for wv in w_scan])
fig2, ax = plt.subplots(figsize=(12, 4))
ax.plot(w_scan, overlap, color='darkred')
ax.set(xlabel="w", ylabel="self-overlap <F(0),F(w)>",
       title="v2 recurrence: revivals at Dw = phi^2 ~ 2.618")
ax.grid(alpha=0.3)
plt.tight_layout()
plt.savefig("outputs/fraymus_v2_returns.png", dpi=150)

# w sweep
fig3, ax3 = plt.subplots(figsize=(7, 7))
F0 = fraymus_v2(X, Y, 3, 0.5, 0)
NF = 96


def update(i):
    wv = 2 * np.pi * i / NF
    ax3.clear()
    ax3.contourf(X, Y, fraymus_v2(X, Y, 3, 0.5, wv), 40, cmap='twilight',
                 vmin=F0.min(), vmax=F0.max())
    ax3.set_aspect('equal'); ax3.axis('off')
    ax3.set_title(f"v2 w sweep, w={wv:.2f}")
    return []


FuncAnimation(fig3, update, frames=NF, interval=80, blit=False).save(
    "outputs/fraymus_v2_w_sweep.gif", PillowWriter(fps=14))
print("saved v2 outputs")
