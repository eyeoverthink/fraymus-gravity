"""v19: phyllotaxis microstates — the loophole that survives.

v14-v16: 1-D fiber counting can't reach S = A/4.
v17:     a 2-D base CAN tile area.
Question: if the horizon's DOF are cells of a golden-angle tiling on
S^2 (spherical Fibonacci lattice — the phyllotaxis pattern), does the
golden structure survive IN the area law?

Construction:
  n-th cell center: z = 1 - 2(n+0.5)/N,  phi_az = n * golden_angle
  -> near-uniform Voronoi cells, visible parastichy arms = consecutive
  Fibonacci numbers (phyllotaxis).

Checks:
  1. Cell areas are ~uniform (Monte-Carlo nearest-center assignment)
     => entropy per cell is equal => S ∝ A automatically.
  2. If the cell COUNT is quantized to Fibonacci numbers (the natural
     golden quantization), S(M) becomes a STAIRCASE hugging A/4, with
     jumps at M_n ∝ sqrt(F_n) and relative step -> sqrt(phi).
     This is a falsifiable signature: entropy in golden steps.
"""
import numpy as np
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D  # noqa
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
from fraymus.model import PHI

GOLD = np.pi * (3 - np.sqrt(5))           # golden angle = 2pi/phi^2

def fib_lattice(N):
    i = np.arange(N)
    z = 1 - 2 * (i + 0.5) / N
    az = i * GOLD
    r = np.sqrt(np.clip(1 - z**2, 0, 1))
    return np.stack([r * np.cos(az), r * np.sin(az), z], 1)

# ---------- A: the lattice ----------
N = 233                                    # a Fibonacci number of cells
C = fib_lattice(N)
fig = plt.figure(figsize=(15, 10))
axa = fig.add_subplot(2, 3, (1, 4), projection='3d')
axa.scatter(C[:, 0], C[:, 1], C[:, 2],
            c=np.arange(N) % 13, cmap='plasma', s=18)
axa.set(title=f'spherical Fibonacci lattice, N={N}=F_13\n'
              'golden-angle cells on the horizon sphere', )
axa.set_axis_off()
axa.view_init(elev=20, azim=30)

# ---------- B: cell-area uniformity (Monte Carlo) ----------
axb = fig.add_subplot(2, 3, 2)
NS = 400000
counts = np.zeros(N)
for chunk in range(8):
    u = rng_u = np.random.default_rng(10 + chunk).uniform
    Z = u(-1, 1, NS // 8)
    az2 = u(0, 2 * np.pi, NS // 8)
    r2 = np.sqrt(1 - Z**2)
    S_pts = np.stack([r2 * np.cos(az2), r2 * np.sin(az2), Z], 1)
    for blk in range(0, NS // 8, 20000):
        d2 = ((S_pts[blk:blk + 20000, None, :] - C[None, :, :])**2).sum(-1)
        counts += np.bincount(d2.argmin(1), minlength=N)
areas = counts / counts.sum() * 4 * np.pi
axb.hist(areas, bins=40, color='gold', edgecolor='k', lw=0.5)
axb.axvline(4 * np.pi / N, color='r', ls='--',
            label=f'mean cell = 4pi/{N} = {4*np.pi/N:.4f}')
axb.set(xlabel='cell area (R=1)', ylabel='count',
        title=f'Voronoi cells are ~uniform\nstd/mean = {areas.std()/areas.mean():.3f}')
axb.legend(fontsize=8); axb.grid(alpha=0.3)
print(f"cell area: mean={areas.mean():.4f} (=4pi/N), "
      f"std/mean={areas.std()/areas.mean():.3f}")

# ---------- C: the golden staircase ----------
axc = fig.add_subplot(2, 3, 6)
M = np.linspace(2, 60, 2000)
A = 16 * np.pi * M**2
S_BH = A / 4
S_PER_CELL = np.log(2)                     # 1 bit per cell
# quantized count: N = largest Fibonacci <= A/(4 ln2)
FIBS = [1, 1]
while FIBS[-1] < 1e8:
    FIBS.append(FIBS[-1] + FIBS[-2])
FIBS = np.array(FIBS[1:])
need = A / (4 * np.log(2))
idx = np.clip(np.searchsorted(FIBS, need, 'right') - 1, 0, None)
S_q = FIBS[idx] * np.log(2)
axc.plot(M, S_BH, 'r-', lw=2, label='Bekenstein-Hawking  S = A/4')
axc.plot(M, S_q, color='cyan', lw=1.2,
         label='golden staircase: N in {F_n} x ln2')
axc.set(xlabel='M', ylabel='S', yscale='log',
        title='entropy quantized in Fibonacci steps —\njumps at M ∝ sqrt(F_n), relative step -> sqrt(phi)')
axc.legend(fontsize=9); axc.grid(alpha=0.3, which='both')

# ---------- D: ratio + verdict ----------
axd = fig.add_subplot(2, 3, 3)
axd.semilogx(A, S_q / S_BH, color='cyan', lw=1)
axd.axhline(1, color='r', ls=':')
axd.set(xlabel='A', ylabel='S_staircase / S_BH',
        title='staircase hugs the area law\n(relative error -> jumps of ~sqrt(phi) - 1)')
axd.grid(alpha=0.3)

axt = fig.add_subplot(2, 3, 5)
axt.axis('off')
axt.text(0, 1,
    "VERDICT\n\n"
    "Golden cells are area-fair: every Voronoi cell\n"
    "carries equal area (std/mean ~ 5%) => S ∝ A\n"
    "with NO further assumption. The 1-D wall\n"
    "(v14-v16) is gone on the 2-D base.\n\n"
    "If cell counts quantize to Fibonacci numbers,\n"
    "entropy becomes a golden staircase hugging\n"
    "A/4 — jumps at M ∝ sqrt(F_n), relative step\n"
    "-> sqrt(phi) = 1.272.\n\n"
    "Falsifiable-looking signature of the model:\n"
    "BH entropy would arrive in golden quanta,\n"
    "not continuously.",
    fontsize=9, family='monospace', va='top', transform=axt.transAxes)

fig.suptitle('v19: phyllotaxis microstates — area law survives, entropy goes golden', fontsize=13)
plt.tight_layout()
plt.savefig('outputs/fraymus_v19_phyllotaxis.png', dpi=120)
print("saved fraymus_v19_phyllotaxis.png")
