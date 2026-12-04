"""Lissajous: ratio 3:2 closes, ratio phi:1 never closes (the video's point)."""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter
from fraymus import PHI

T_ALL = np.linspace(0, 14 * np.pi, 12000)
NF = 150
xa, ya = np.cos(3 * T_ALL), np.sin(2 * T_ALL)
xb, yb = np.cos(PHI * T_ALL), np.sin(T_ALL)
d_rat = np.hypot(xa - xa[0], ya - ya[0])
d_phi = np.hypot(xb - xb[0], yb - yb[0])

fig = plt.figure(figsize=(13, 8))
ar_, ap_, ad = (fig.add_subplot(2, 2, 1), fig.add_subplot(2, 2, 2),
                fig.add_subplot(2, 1, 2))
tr_r, = ar_.plot([], [], lw=0.9, color='tab:blue')
dot_r, = ar_.plot([], [], 'o', color='red')
ar_.set(xlim=(-1.15, 1.15), ylim=(-1.15, 1.15), aspect='equal',
        title="ratio 3:2 closes at t=2pi"); ar_.grid(alpha=0.3)
tr_p, = ap_.plot([], [], lw=0.7, color='darkgoldenrod')
dot_p, = ap_.plot([], [], 'o', color='red')
ap_.set(xlim=(-1.15, 1.15), ylim=(-1.15, 1.15), aspect='equal',
        title="ratio phi:1 never closes"); ap_.grid(alpha=0.3)
ad.plot(T_ALL, d_rat, lw=0.8, label='3:2')
ad.plot(T_ALL, d_phi, lw=0.8, color='darkgoldenrod', label='phi:1')
marker, = ad.plot([], [], 'o', color='red')
ad.set(xlim=(0, T_ALL[-1]), xlabel='t', ylabel='distance from start',
       title='near-returns land at Fibonacci times, never zero')
ad.legend(); ad.grid(alpha=0.3)
plt.tight_layout()
step = len(T_ALL) // NF


def update(i):
    m = min((i + 1) * step, len(T_ALL))
    tr_r.set_data(xa[:m], ya[:m]); dot_r.set_data([xa[m - 1]], [ya[m - 1]])
    tr_p.set_data(xb[:m], yb[:m]); dot_p.set_data([xb[m - 1]], [yb[m - 1]])
    marker.set_data([T_ALL[m - 1]], [d_phi[m - 1]])
    return tr_r, tr_p


FuncAnimation(fig, update, frames=NF, interval=50, blit=False).save(
    "outputs/fraymus_lissajous.gif", PillowWriter(fps=20))
print("saved fraymus_lissajous.gif")
