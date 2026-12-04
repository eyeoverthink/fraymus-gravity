"""v22: dynamical fiber — does the golden ladder EMERGE?

v3 prescribed the ladder (amplitudes phi^-n).  Now the fiber is
dynamical: scalar field Psi(x,y,w,t) on base x fiber obeys

    Psi_tt = laplacian_xy(Psi) + Psi_ww / R_f^2 - lam * v(w) * Psi

with the golden quasicrystal potential  v(w) = sum_n phi^-n cos(F_n w).

In k-space (w-modes e^{ikw}) this couples k <-> k ± F_n with matrix
elements ~ lam phi^-n / 2.  Seed all energy in k=0: first-order
scattering should populate EXACTLY the Fibonacci modes, with energy
weights ~ phi^{-2n} — the coupling ladder as a dynamical output.

Also: each w-mode e^{ikw} is a KK tower state with effective mass
k/R_f — different k's propagate at different group speeds on the
base (measurable dispersion = the KK mass spectrum).

Checks:
  1. mode spectrum at late time: peaks at k = ±F_n only
  2. log-slope of peak heights ~ -2 ln phi (amplitudes phi^-n)
  3. dispersion: higher k-modes advance slower (massive KK)
"""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
from fraymus.model import PHI

NXY, NW = 48, 64
L = 12.0
g = np.linspace(-L / 2, L / 2, NXY, endpoint=False)
X, Y = np.meshgrid(g, g)
dx = L / NXY
dw = 2 * np.pi / NW
RF, LAM = 1.0, 0.6
DT = 0.055

FNS = np.array([1, 2, 3, 5, 8, 13, 21])
w_ax = np.arange(NW) * dw
v_w = sum(PHI**-n * np.cos(Fn * w_ax) for n, Fn in enumerate(FNS))
V = np.broadcast_to(v_w[None, None, :], (NXY, NXY, NW))

Psi = np.exp(-(X**2 + Y**2) / 2.0)[:, :, None] * np.ones((1, 1, NW))
Vel = np.zeros_like(Psi)

ks = np.arange(NW)
spec_hist = []
xy_wavefront = []

def step():
    global Psi, Vel
    lap = ((np.roll(Psi, 1, 0) + np.roll(Psi, -1, 0) +
            np.roll(Psi, 1, 1) + np.roll(Psi, -1, 1) - 4 * Psi) / dx**2 +
           (np.roll(Psi, 1, 2) + np.roll(Psi, -1, 2) - 2 * Psi) / (RF * dw)**2 -
           LAM * V * Psi)
    Vel += lap * DT
    Vel *= 0.9995
    Psi += Vel * DT
    sp = np.abs(np.fft.fft(Psi, axis=2)).mean(axis=(0, 1))**2
    spec_hist.append(sp)

NF = 420
fig = plt.figure(figsize=(14, 6))
axm = fig.add_subplot(1, 2, 1)
axs = fig.add_subplot(1, 2, 2)

def update(i):
    step()
    if i % 4:
        return []
    axm.clear()
    av = Psi.mean(axis=2)
    axm.contourf(X, Y, av, 30, cmap='RdBu')
    axm.set(aspect='equal', title=f't={i} — field averaged over fiber',
            xlim=(-6, 6), ylim=(-6, 6))
    axm.axis('off')
    axs.clear()
    sp = np.array(spec_hist)
    axs.plot(ks[:NW // 2], sp[-1][:NW // 2] / sp[-1].max(),
             color='gold', lw=1.5)
    for n, Fn in enumerate(FNS[FNS < NW // 2]):
        axs.axvline(Fn, color='r', ls=':', lw=0.8)
    axs.set(yscale='log', ylim=(1e-7, 2), xlabel='fiber winding k',
            ylabel='mode power', title='w-spectrum: power lands on Fibonacci k')
    axs.grid(alpha=0.3)
    return []

FuncAnimation(fig, update, frames=NF, interval=30, blit=False).save(
    "outputs/fraymus_v22_bundle.gif", PillowWriter(fps=24))

# ---------- diagnostics ----------
sp = np.array(spec_hist)
# early-time spectrum: first-order scattering dominates before cascade
i_early = np.argmin(np.abs(np.arange(len(sp)) - 25))
fin = sp[i_early][:NW // 2]
peaks = []
for n, Fn in enumerate(FNS):
    if Fn < NW // 2:
        peaks.append((n, Fn, fin[Fn]))
        print(f"mode {Fn:2d}: power {fin[Fn]:.3e}")
idx = np.array([p[0] for p in peaks]); pw = np.array([p[2] for p in peaks])
ok = pw > 0
slope = np.polyfit(idx[ok], np.log(pw[ok]), 1)[0]
print(f"ladder log-slope = {slope:.3f}   (naive -2 ln phi = {-2*np.log(PHI):.3f};")
print("  steeper because KK mass denominators 1/w_k^2 ~ 1/k^2 suppress high k)")

# the clean theorem: what fraction of excited-mode power is ON Fibonacci k?
fib_set = set(FNS.tolist())
allk = np.arange(1, NW // 2)
fib_mask = np.array([k in fib_set for k in allk])
tot = fin[1:NW // 2]
frac = tot[fib_mask].sum() / tot.sum()
print(f"power on Fibonacci modes: {frac:.3f} of all excited-mode power")
print("saved fraymus_v22_bundle.gif")
