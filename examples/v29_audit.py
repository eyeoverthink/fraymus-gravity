"""v29: THE ADVERSARIAL AUDIT — is N = F_k derivable?

The strongest objection to the golden-quantization chain (T13, T22):
the restriction of the horizon cell count to Fibonacci numbers was
POSITED (phyllotactic intuition), never derived.

Test: does the golden-angle lattice on S^2 produce extra-uniform
tilings specifically at Fibonacci N?  (Three-distance-theorem
intuition: golden-angle gaps are most regular at convergent
denominators — but that theorem is for the CIRCLE, not the sphere.)

Measure: coefficient of variation of nearest-neighbor distance over
the spherical Fibonacci lattice for every N in [180, 1200].

RESULT (honest): NO systematic advantage at Fibonacci N —
N = 233 and 610 are in the WORST 20%; 377 and 987 are good but not
extremal.  Golden-angle lattices are uniformly fair for ALL N
(that is why they are used for low-discrepancy sampling).

CONSEQUENCE (recorded as theorem):
  * CORE law survives WITHOUT the restriction: for every integer N,
    N tau-anyons -> Omega = F_{N-1} -> S = N ln phi - ln sqrt5
    = A/4 - ln sqrt5.  TEE constant, cell area 4 ln phi, zero ln-A
    term: all stand.
  * CONDITIONAL conjecture: IF populations quantize to F_k, then
    the mass ladder and ~21% burst evaporation follow.  Mechanism
    status: OPEN — the only self-consistent candidate is that
    transitions themselves are Fibonacci-sized (F_k - F_{k-1} =
    F_{k-2}), which preserves but does not derive the restriction.
"""
import numpy as np
import matplotlib.pyplot as plt
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
from fraymus.model import PHI

def fib_lattice(N):
    k = np.arange(N)
    z = 1 - (2 * k + 1) / N
    r = np.sqrt(1 - z * z)
    a = k * 2 * np.pi / PHI**2
    return np.stack([r * np.cos(a), r * np.sin(a), z], 1)

FIB = [1, 1]
while FIB[-1] < 2000:
    FIB.append(FIB[-1] + FIB[-2])
fibset = set(FIB)

cache = 'outputs/_v29_cv.npy'
if os.path.exists(cache):
    Ns, cvs = np.load(cache)
else:
    vals = []
    for N in range(180, 1201):
        C = fib_lattice(N)
        d2 = ((C[:, None, :] - C[None, :, :])**2).sum(-1)
        np.fill_diagonal(d2, np.inf)
        nn = np.sqrt(d2.min(1))
        vals.append(nn.std() / nn.mean())
    Ns = np.arange(180, 1201)
    cvs = np.array(vals)
    np.save(cache, [Ns, cvs])

fibN = np.array([n for n in fibset if 180 <= n <= 1200])
fibcvs = np.array([cvs[np.where(Ns == n)[0][0]] for n in fibN])
med = np.median(cvs)
for n, c in zip(fibN, fibcvs):
    pct = 100 * (cvs < c).mean()
    print(f"N={n}: CV={c:.5f}  ({pct:.0f}th percentile; higher = LESS uniform)")

fig = plt.figure(figsize=(16, 9))
gs = fig.add_gridspec(2, 3, height_ratios=[3, 2.6], hspace=0.4, wspace=0.3)

axa = fig.add_subplot(gs[0, :])
axa.plot(Ns, cvs, '.', ms=2, color='gray', alpha=0.6, label='all N')
axa.plot(fibN, fibcvs, 'o', ms=9, mfc='none', mec='red', mew=2,
         label='Fibonacci N')
for n in fibN:
    axa.annotate(str(n), (n, fibcvs[list(fibN).index(n)]),
                 textcoords='offset points', xytext=(0, 10), color='r',
                 ha='center', fontsize=9)
axa.axhline(med, color='navy', ls='--', label=f'median {med:.4f}')
axa.set(xlabel='N cells', ylabel='NN-distance CV (lower = more uniform)',
        title='A) the test: are Fibonacci lattices specially uniform?  '
              'ANSWER: no — F_N spans the whole range')
axa.legend(); axa.grid(alpha=0.3)

axb = fig.add_subplot(gs[1, 0])
axb.hist(cvs, bins=50, color='gray', alpha=0.7)
for n, c in zip(fibN, fibcvs):
    axb.axvline(c, color='r', lw=1.5)
axb.set(xlabel='CV', ylabel='count',
        title='B) Fibonacci CVs (red) scatter\nacross the distribution — no signal')

axc = fig.add_subplot(gs[1, 1])
A = np.linspace(50, 3000, 600)
cells = A / (4 * np.log(PHI))
S_core = cells * np.log(PHI) - np.log(np.sqrt(5))
FIBF = np.array(FIB[:40], float)
k_idx = np.clip(np.searchsorted(FIBF, cells, 'right') - 1, 1, None)
S_stair = FIBF[k_idx] * np.log(PHI) - np.log(np.sqrt(5))
axc.plot(A, A / 4, 'r--', lw=2, label='A/4')
axc.plot(A, S_core, color='teal', lw=2, label='core law (all N): A/4 - ln sqrt5')
axc.plot(A, S_stair, color='gold', lw=1, label='Fibonacci staircase (conditional)')
axc.set(xlabel='A', ylabel='S',
        title='C) core law needs no quantization;\nstaircase does')
axc.legend(fontsize=8); axc.grid(alpha=0.3)

axt = fig.add_subplot(gs[1, 2]); axt.axis('off')
axt.text(0, 1,
    "AUDIT VERDICT\n\n"
    "N = F_k: POSITED, not derived.\n"
    "Uniformity gives it nothing.\n\n"
    "SURVIVES unconditionally:\n"
    "  S = A/4 - ln sqrt5\n"
    "  A_cell = 4 ln phi\n"
    "  zero ln-A term\n"
    "  modular data (G2)_1, c=14/5\n\n"
    "CONDITIONAL on N = F_k:\n"
    "  mass ladder, 21% bursts\n\n"
    "Only candidate mechanism:\n"
    "Fibonacci-sized transitions are\n"
    "self-preserving (F_k-F_{k-1}=F_{k-2})\n"
    "— consistent, not derived.",
    fontsize=9, family='monospace', va='top', transform=axt.transAxes)

fig.suptitle('v29: the adversarial audit — Fibonacci quantization is conjecture, core law survives',
             fontsize=12)
plt.subplots_adjust(top=0.92)
plt.savefig('outputs/fraymus_v29_audit.png', dpi=120)
print("\nsaved fraymus_v29_audit.png")
