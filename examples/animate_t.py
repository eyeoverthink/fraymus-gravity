"""v1 t-decay animation (z=3 so the t-term is nonzero)."""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter
from fraymus import fraymus_v1

x = np.linspace(-10, 10, 100)
X, Y = np.meshgrid(x, np.linspace(-10, 10, 100))
Z_F, W_F, T_MAX, NF = 3.0, 0.0, 10.0, 60

fig, (ax_m, ax_l) = plt.subplots(1, 2, figsize=(13, 5.5))
F0 = fraymus_v1(X, Y, Z_F, 0, W_F)
ax_m.contourf(X, Y, F0, 20, cmap='viridis', vmin=F0.min(), vmax=F0.max())
line, = ax_l.plot(x, fraymus_v1(x, 0, Z_F, 0, W_F), color='darkgreen')
ax_l.set(xlim=(-10, 10), ylim=(-2.2, 2.2), xlabel="X (y=0)", ylabel="Field",
         title=f"z={Z_F}, w={W_F}")
ax_l.grid(alpha=0.3)
plt.tight_layout()


def update(i):
    t = T_MAX * i / (NF - 1)
    F = fraymus_v1(X, Y, Z_F, t, W_F)
    ax_m.clear()
    ax_m.contourf(X, Y, F, 20, cmap='viridis', vmin=F0.min(), vmax=F0.max())
    ax_m.set_title(f"v1 slice, t={t:.2f}")
    line.set_ydata(fraymus_v1(x, 0, Z_F, t, W_F))
    return line,


FuncAnimation(fig, update, frames=NF, interval=80, blit=False).save(
    "outputs/fraymus_t_evolution.gif", PillowWriter(fps=12))
print("saved fraymus_t_evolution.gif")
