"""v32: the cloak and the hole — two regimes of one transformation map.

Transformation optics: a coordinate map F stretches a point into a
shell; waves follow F(straight virtual rays) -> they bend around the
cavity and exit unshifted.  det J -> 0 / singular values at the inner
boundary demand anisotropic extreme materials.

The framework already runs on this math: the conformal metric
e^{2u} IS a refractive index profile, and the v24 lapse collapse
alpha -> 0 is the same singular limit as the cloak's det J -> 0.

Demo:
  A) Pendry cloak: physical rays = F(straight virtual rays),
     F: r = R1 + (R2-R1) r'/R2.  Rays hug the cavity, exit parallel.
  B) a GOLDEN-profile cloak r = R1 + (R2-R1)(r'/R2)^phi — nonlinear
     warping, still cloaks geometrically (any monotone map does).
  C) the black hole = the singular limit: index n(r) = e^{2u} rising
     inward; rays below critical impact are CAPTURED, not guided around
     (v12 physics) — the point-blow-up taken all the way.
  D) the singularity dictionary: det J / effective profile at the
     inner boundary — cloak (regularized) vs hole (maximal).
"""
import numpy as np
import matplotlib.pyplot as plt
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
from fraymus.model import PHI

R1, R2 = 1.0, 2.2

def pendry(rp):                        # virtual -> physical radius
    return R1 + (R2 - R1) * rp / R2
def golden(rp):
    return R1 + (R2 - 0 * rp) * (rp / R2)**PHI   # golden-power warping
def golden_map(rp):
    return R1 + (R2 - R1) * (rp / R2)**PHI

def map_ray(b, F, n=1200):
    """Physical ray = F(virtual straight line y'=b)."""
    x = np.linspace(-4, 4, n)
    y = np.full_like(x, b)
    rp = np.hypot(x, y)
    th = np.arctan2(y, x)
    inside = rp < R2
    r = np.where(inside, F(rp), rp)
    return np.stack([r * np.cos(th), r * np.sin(th)], 1), inside

# ---- black-hole index profile + eikonal rays -------------------------------
# n(r) = e^{2u} = (r/Rout)^{-kM/pi} : rises inward -> bends light in
KAPPA_M = 0.55
def n_hole(r):
    return np.where(r > 0.55, (r / 4.0) ** (-KAPPA_M / np.pi), 1e6)

def trace_hole(b, steps=4000, ds=0.004):
    """eikonal: d/ds(n dr/ds) = grad n  ->  r'' = grad ln n - (r'.grad ln n) r'"""
    pos = np.array([-4.0, b]); vel = np.array([1.0, 0.0])
    pts = [pos.copy()]
    for _ in range(steps):
        r = np.hypot(*pos)
        if r < 0.55:                       # captured
            pts.append(pos.copy()); break
        h = 1e-4
        gx = (np.log(n_hole(np.hypot(pos[0]+h, pos[1]))) -
              np.log(n_hole(np.hypot(pos[0]-h, pos[1])))) / (2*h)
        gy = (np.log(n_hole(np.hypot(pos[0], pos[1]+h))) -
              np.log(n_hole(np.hypot(pos[0], pos[1]-h)))) / (2*h)
        acc = np.array([gx, gy]) - (vel[0]*gx + vel[1]*gy) * vel
        vel = vel + acc * ds
        vel = vel / np.hypot(*vel)
        pos = pos + vel * ds
        pts.append(pos.copy())
        if np.hypot(*pos) > 4.2 and pos[0] > 0: break
    return np.array(pts)

# ======== figure =============================================================
fig = plt.figure(figsize=(17, 10))
gs = fig.add_gridspec(2, 2, hspace=0.32, wspace=0.25)

for col, (F, name) in enumerate([(pendry, 'Pendry linear map'),
                                 (golden_map, 'golden-power map (r/R_2)^phi')]):
    ax = fig.add_subplot(gs[0, col])
    for b in np.linspace(-1.9, 1.9, 17):
        ray, ins = map_ray(b, F)
        ax.plot(ray[:, 0], ray[:, 1], color='dodgerblue', lw=1)
    ax.add_patch(plt.Circle((0, 0), R1, color='gold', alpha=0.9, zorder=5))
    ax.add_patch(plt.Circle((0, 0), R2, fill=False, color='k', ls='--'))
    ax.set(xlim=(-4, 4), ylim=(-4, 4), aspect='equal',
           title=f'A{col+1}) {name}: rays hug the cavity, exit unshifted')
    ax.annotate('CAVITY\n(hidden)', (0, 0), ha='center', va='center',
                fontsize=8, zorder=6)

axc = fig.add_subplot(gs[1, 0])
for b in np.linspace(0.2, 3.4, 16):
    for s in (1, -1):
        ray = trace_hole(b * s)
        c = 'crimson' if np.hypot(*ray[-1]) < 0.6 else 'dodgerblue'
        axc.plot(ray[:, 0], ray[:, 1], color=c, lw=1)
axc.add_patch(plt.Circle((0, 0), 0.55, color='k', zorder=5))
axc.annotate('HORIZON\n(captured)', (0, 0), ha='center', va='center',
             color='w', fontsize=8, zorder=6)
axc.set(xlim=(-4, 4), ylim=(-4, 4), aspect='equal',
        title='B) the singular limit: n = e^{2u} rises inward — '
              'rays are CAPTURED (red), not guided around')

axd = fig.add_subplot(gs[1, 1])
rp = np.linspace(1e-3, R2, 800)
detJ_p = pendry(rp) / rp * np.gradient(pendry(rp), rp)
detJ_g = golden_map(rp) / rp * np.gradient(golden_map(rp), rp)
axd.semilogy(rp, detJ_p, color='navy', label='Pendry det J')
axd.semilogy(rp, detJ_g, color='gold', label='golden det J')
rh = np.linspace(0.56, 3, 500)
axd.semilogy(rh, n_hole(rh), color='crimson',
             label='hole: n = e^{2u} (effective)')
axd.axvline(R1 / (R2 - R1) * 0 + 0.001, color='k', ls=':')
axd.set(xlabel='radius', ylabel='singular measure (log)',
        title='C) the singularity dictionary:\n'
              'det J -> inf at mapped origin (cloaks)  ~  alpha -> 0 / n -> inf (hole)')
axd.legend(); axd.grid(alpha=0.3, which='both')
axd.text(0.02, 0.03,
         "dictionary:  det J -> 0  <->  lapse alpha -> 0 (v24)\n"
         "             cavity      <->  horizon\n"
         "             virtual pt  <->  singularity\n"
         "             regularized <->  capped lapse / trapped-region freeze",
         fontsize=9, family='monospace', transform=axd.transAxes)

fig.suptitle('v32: the cloak and the hole — transformation optics and collapse are one math',
             fontsize=13)
plt.savefig('outputs/fraymus_v32_cloak.png', dpi=120)
print("saved fraymus_v32_cloak.png")
