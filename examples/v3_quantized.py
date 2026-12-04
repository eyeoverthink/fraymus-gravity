"""v3: KK-healed field, warp-factor curvature, coupling ladder + spectrum."""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter
from fraymus import fraymus_v2, fraymus_v3, PHI, FIB, curvature

g = np.linspace(-10, 10, 400)
X, Y = np.meshgrid(g, g)
dg = g[1] - g[0]
WARP = 0.35

# healed defect
fig, axs = plt.subplots(1, 3, figsize=(16, 5.5))
for ax, (wv, fn, lab) in zip(axs, [
        (0.5, fraymus_v2, "v2: branch cut (irrational winding)"),
        (0.5, fraymus_v3, "v3: KK-quantized, cut healed"),
        (1.2, fraymus_v3, "v3 w=1.2: rotates, single-valued")]):
    ax.contourf(X, Y, fn(X, Y, 3, 0.5, wv), 40, cmap='twilight')
    ax.set_title(lab); ax.set_aspect('equal'); ax.axis('off')
plt.tight_layout(); plt.savefig("outputs/fraymus_v3_healed.png", dpi=150)

# gravity: warp factor -> curvature
F = fraymus_v3(X, Y, 3, 0.5, 0.0)
u = WARP * F
K = curvature(u, dg)
fig2 = plt.figure(figsize=(16, 5.5))
ax1 = fig2.add_subplot(1, 3, 1, projection='3d')
ax1.plot_surface(X, Y, np.exp(2 * u), rstride=6, cstride=6,
                 cmap='twilight', linewidth=0)
ax1.set_title("warped slice e^{2u}"); ax1.set_axis_off()
ax2 = fig2.add_subplot(1, 3, 2)
cs = ax2.contourf(X, Y, K, 40, cmap='RdBu_r')
fig2.colorbar(cs, ax=ax2)
ax2.set_title("K = -e^{-2u} lap u"); ax2.set_aspect('equal'); ax2.axis('off')
ax3 = fig2.add_subplot(1, 3, 3)
ax3.contourf(X, Y, F, 40, cmap='twilight')
ax3.set_title("field F"); ax3.set_aspect('equal'); ax3.axis('off')
plt.tight_layout(); plt.savefig("outputs/fraymus_v3_gravity.png", dpi=150)

# ladder + measured angular spectrum
fig3, (a1, a2) = plt.subplots(1, 2, figsize=(14, 5))
ns = np.arange(1, 8)
a1.semilogy(ns, PHI**-ns, 'o-', color='darkred')
a1.set(xlabel="mode n", ylabel="phi^{-n}",
       title=f"ladder spacing ln phi = {np.log(PHI):.4f}")
a1.grid(alpha=0.3, which='both')
r0 = 6.0
th = np.linspace(0, 2 * np.pi, 4096, endpoint=False)
fcirc = fraymus_v3(r0 * np.cos(th), r0 * np.sin(th), 3, 0.5, 0.0)
spec = np.abs(np.fft.rfft(fcirc)) / len(th)
a2.stem(np.arange(30), spec[:30], basefmt=' ')
for f in set(FIB[1:]):
    a2.axvline(f, color='purple', ls=':', alpha=0.6)
a2.set(xlabel="angular mode m", ylabel="|FFT|",
       title=f"spectrum at r={r0}: Fibonacci windings (dotted)")
a2.grid(alpha=0.3)
plt.tight_layout(); plt.savefig("outputs/fraymus_v3_ladder.png", dpi=150)

# healed w sweep
fig4, ax4 = plt.subplots(figsize=(7, 7))
F0 = fraymus_v3(X, Y, 3, 0.5, 0.0)
NF = 96


def update(i):
    wv = 2 * np.pi * i / NF
    ax4.clear()
    ax4.contourf(X, Y, fraymus_v3(X, Y, 3, 0.5, wv), 40, cmap='twilight',
                 vmin=F0.min(), vmax=F0.max())
    ax4.set_aspect('equal'); ax4.axis('off')
    ax4.set_title(f"v3 w sweep, w={wv:.2f}")
    return []


FuncAnimation(fig4, update, frames=NF, interval=80, blit=False).save(
    "outputs/fraymus_v3_w_sweep.gif", PillowWriter(fps=14))
print("saved v3 outputs")
