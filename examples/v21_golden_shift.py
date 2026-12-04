"""v21: the ladder IS the entropy — golden-mean shift.

Two framework constants that were never connected:

  v3 coupling ladder:  amplitudes phi^-n, log-spacing ln phi = 0.4812
  microstate counting: how many states on N horizon cells?

Golden-mean shift: binary strings with no two adjacent 1s (a hard-core
/Pauli-like exclusion on neighboring cells).  Counted EXACTLY by
Fibonacci numbers:

    open chain: Omega(N) = F_{N+2}
    ring:       Omega(N) = tr(T^N) = phi^N + (-phi)^-N = Lucas L_N

with transfer matrix T = [[1,1],[1,0]] whose eigenvalues are
phi and -1/phi.  Entropy per site -> ln phi = 0.4812 — the SAME
number as the coupling-ladder slope.  The ladder and the state count
are one spectrum: phi is the Perron eigenvalue of the golden constraint.

Checks:
  1. exact enumeration vs F_{N+2} / Lucas numbers
  2. S/N -> ln phi (compare v3's measured 0.4812)
  3. generalize: "no k adjacent" -> tribonacci constant etc.
     phi is the SIMPLEST nontrivial case (k=2)
"""
import numpy as np
import matplotlib.pyplot as plt
import sys, os, itertools
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
from fraymus.model import PHI

FIB = [1, 1]
for _ in range(70):
    FIB.append(FIB[-1] + FIB[-2])

T = np.array([[1, 1], [1, 0]])

def omega_open(N):                       # no-adjacent-1s strings, length N
    return FIB[N + 1]                    # F_{N+2} with FIB=[1,1,2,..]

def omega_ring(N):
    return int(round(np.trace(np.linalg.matrix_power(T, N))))

def brute(N, ring):
    cnt = 0
    for bits in itertools.product((0, 1), repeat=N):
        ok = all(not (bits[i] == 1 and bits[(i + 1) % N] == 1)
                 for i in range(N)) if ring else \
             all(not (bits[i] == 1 and bits[i + 1] == 1)
                 for i in range(N - 1))
        cnt += ok
    return cnt

print("verification:  N   exact   F_{N+2}   |   ring: exact  tr(T^N)  Lucas")
for N in range(3, 15):
    print(f"               {N:2d}   {brute(N, False):5d}  {omega_open(N):5d}   |"
          f"        {brute(N, True):5d}  {omega_ring(N):5d}")

# ---------- entropy per site ----------
NMAX = 60
S_per_site = np.array([np.log(omega_open(n)) / n for n in range(3, NMAX)])
lucas = np.log(PHI)                      # = 0.4812

# ---------- generalization: no-k-adjacent-1s ----------
def transfer_entropy(k):
    """Perron eigenvalue of k-step constraint; k=2 -> phi."""
    M = np.zeros((k, k)); M[0, 0] = 1; M[0, -1] = 1
    M[1:, :-1] = np.eye(k - 1)
    ev = np.linalg.eigvals(M)
    lmax = max(ev.real[ev.real > 0])
    return np.log(lmax)

ks = range(2, 8)
ents = [transfer_entropy(k) for k in ks]
names = {2: 'phi (Fibonacci)', 3: 'tribonacci', 4: 'tetranacci',
         5: 'pentanacci', 6: 'hexanacci', 7: 'heptanacci'}
print("\ngeneralized constraints:  k   entropy/site")
for k, e in zip(ks, ents):
    print(f"                         {k}   {e:.4f}   ({names[k]})")
print("  -> k=inf would give ln 2 = 0.693 (no constraint)")

# ---------- figure ----------
fig = plt.figure(figsize=(15, 8))

axa = fig.add_subplot(2, 3, (1, 4))
Nplot = np.arange(3, NMAX)
axa.semilogy(Nplot, [omega_open(n) for n in Nplot], 'o', color='gold',
             ms=3, label='Omega(N) exact = F_{N+2}')
axa.semilogy(Nplot, PHI**Nplot * np.sqrt(5) / PHI**2 * 1, 'r--', lw=1.5,
             label='~ phi^N  (leading eigenvalue)')
axa.set(xlabel='N cells', ylabel='Omega(N)',
        title='A) hard-core lattice gas: states counted by Fibonacci numbers')
axa.legend(fontsize=9); axa.grid(alpha=0.3, which='both')

axb = fig.add_subplot(2, 3, 2)
axb.plot(range(3, NMAX), S_per_site, color='cyan', lw=2,
         label='S/N = ln Omega / N')
axb.axhline(lucas, color='r', ls='--', lw=1.5,
            label=f'ln phi = {lucas:.4f}  (= v3 ladder slope!)')
axb.axhline(np.log(2), color='gray', ls=':', lw=1, label='ln 2 (unconstrained)')
axb.set(xlabel='N', ylabel='S per site',
        title='B) entropy/site -> ln phi: the ladder constant IS an entropy')
axb.legend(fontsize=8); axb.grid(alpha=0.3)

axc = fig.add_subplot(2, 3, 3)
ev = np.linalg.eigvals(T)
axc.bar(['lambda_1', 'lambda_2'], [ev[0].real, ev[1].real],
        color=['gold', 'navy'])
axc.axhline(0, color='k', lw=0.5)
axc.set(ylabel='eigenvalue',
        title=f'C) T = [[1,1],[1,0]] eigenvalues:\nphi = {ev[0].real:.4f},  -1/phi = {ev[1].real:.4f}')
axc.grid(alpha=0.3, axis='y')

axd = fig.add_subplot(2, 3, 5)
axd.plot(list(ks), ents, 'o-', color='gold', lw=2)
for k, e in zip(ks, ents):
    axd.annotate(f'{e:.3f}', (k, e), textcoords='offset points',
                 xytext=(0, 8), fontsize=8, ha='center')
axd.axhline(np.log(2), color='gray', ls=':', lw=1, label='ln 2 limit')
axd.set(xlabel='k (no k adjacent 1s)', ylabel='entropy per site',
        title='D) k-generalized constraints: phi is the SIMPLEST nontrivial\n'
              'nacci constant — minimal constraint, minimal entropy')
axd.legend(fontsize=8); axd.grid(alpha=0.3)

axt = fig.add_subplot(2, 3, 6)
axt.axis('off')
axt.text(0, 1,
    "THE UNIFICATION\n\n"
    "v3:  amplitudes phi^-n  ->  slope ln phi\n"
    "v21: states F_{N+2}     ->  S/site ln phi\n\n"
    "Same number because both are the Perron\n"
    "eigenvalue of T = [[1,1],[1,0]].\n\n"
    "Reading: the golden coupling ladder is the\n"
    "free energy / topological entropy of the\n"
    "golden-mean shift — the simplest subshift\n"
    "of finite type.  phi is not decoration:\n"
    "it's the spectral radius of the constraint.\n\n"
    "Eigendecomposition: phi^N dominates,\n"
    "(-phi)^-N = correction decaying as phi^-2\n"
    "per site — matches the v2 recurrence.",
    fontsize=9, family='monospace', va='top', transform=axt.transAxes)

fig.suptitle('v21: the ladder IS the entropy — phi as Perron eigenvalue of the golden constraint',
             fontsize=12)
plt.tight_layout()
plt.savefig('outputs/fraymus_v21_golden_shift.png', dpi=120)
print("\nsaved fraymus_v21_golden_shift.png")
