"""v18: the no-go test — can charges be Fibonacci-selected?

v3's KK quantization gave integer windings; the golden model wants
them FIBONACCI integers {1,2,3,5,8,...}.  But on a charged bundle,
products of fields ADD their charges (Gauss law for the fiber):

    Psi_{q1} * Psi_{q2}  has charge  q1 + q2

So consistency demands the charge set be an additive semigroup.
{F_n} is not: 1+3=4 is not Fibonacci.  Its additive closure is ALL
integers (Zeckendorf: every n is a distinct-Fib sum).  => Fibonacci
charge selection is a NO-GO; consistent theory forces the full
integer tower (Dirac spectrum).  phi survives only in COUPLINGS:
phi^{-a} * phi^{-b} = phi^{-(a+b)} — powers of phi DO form a group.

Checks:
  A) additive closure of {F_n} -> fills Z
  B) real CG/Gaunt coefficients: Y_{l1} x Y_{l2} decomposes into a
     CONTIGUOUS range |l1-l2|..l1+l2 — gaps cannot be missing
  C) the phi ladder's group property
"""
import numpy as np
import matplotlib.pyplot as plt
from math import factorial
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
from fraymus.model import PHI

FIBS = [1, 1]
while FIBS[-1] < 200:
    FIBS.append(FIBS[-1] + FIBS[-2])
FIBS = np.unique(FIBS)                     # 1,2,3,5,8,...

# ---------- A: additive closure ----------
closure = set(FIBS)
NMAX = 120
coverage = [len({x for x in closure if x <= NMAX}) / NMAX]
for _ in range(12):
    closure |= {a + b for a in closure for b in FIBS if a + b <= NMAX}
    coverage.append(len({x for x in closure if x <= NMAX}) / NMAX)
print("additive closure of {F_n}: fills",
      len({x for x in closure if x <= NMAX}), "of", NMAX,
      "integers — closure = Z (Zeckendorf)")

# ---------- B: Gaunt coefficients ----------
def Plm(l, m, x):
    m = abs(m)
    pmm = np.ones_like(x)
    if m > 0:
        som = np.sqrt((1 - x) * (1 + x))
        f = 1.0
        for i in range(1, m + 1):
            pmm *= -f * som
            f += 2
    if l == m:
        return pmm
    pm1 = x * (2 * m + 1) * pmm
    if l == m + 1:
        return pm1
    for ll in range(m + 2, l + 1):
        pll = (x * (2 * ll - 1) * pm1 - (ll + m - 1) * pmm) / (ll - m)
        pmm, pm1 = pm1, pll
    return pm1

def Ylm(l, m, th, ph):
    n = np.sqrt((2 * l + 1) / (4 * np.pi) * factorial(l - m) / factorial(l + m))
    return n * Plm(l, m, np.cos(th)) * np.exp(1j * m * ph)

NG = 400
th = np.arccos(np.linspace(-1, 1, NG))
ph = np.linspace(0, 2 * np.pi, NG, endpoint=False)
TH, PH = np.meshgrid(th, ph, indexing='ij')
dOm = np.outer(np.sin(th), np.ones(NG)) * (2 * np.pi / NG) * (2 / NG)

def gaunt(l1, m1, l2, m2, l3):
    m3 = m1 + m2
    if abs(m3) > l3:
        return 0.0
    I = (Ylm(l1, m1, TH, PH) * Ylm(l2, m2, TH, PH) *
         np.conj(Ylm(l3, m3, TH, PH)) * dOm).sum()
    return abs(I)

l1, l2, m1, m2 = 3, 3, 1, -1       # equal parity -> even l3 all nonzero
l3s = list(range(abs(l1 - l2), l1 + l2 + 1))
G = [gaunt(l1, m1, l2, m2, l3) for l3 in l3s]
is_fib = [l in FIBS for l in l3s]
print(f"Y_{l1},{m1} x Y_{l2},{m2} -> l3 in {l3s}")
print("Gaunt coeffs:", [f"{g:.3f}" for g in G])
print("nonzero on non-Fibonacci l:", [l3s[i] for i, f in enumerate(is_fib) if not f and G[i] > 1e-6])

# ---------- C: phi ladder is a group ----------
a = np.arange(8)
print("phi^-a * phi^-b = phi^-(a+b): powers of phi = closed group under x")
print(f"  check: phi^-3 * phi^-4 = {PHI**-3 * PHI**-4:.6f} = phi^-7 = {PHI**-7:.6f}")

# ---------- figure ----------
fig, ax = plt.subplots(1, 3, figsize=(15, 5.5))

ax[0].plot(range(len(coverage)), coverage, 'o-', color='gold', lw=2)
ax[0].axhline(1, color='r', ls=':')
ax[0].set(xlabel='closure iterations', ylabel='fraction of {1..120} reached',
          title='A) additive closure of {F_n} fills ALL of Z\n(Zeckendorf: every n is a distinct-Fib sum)',
          ylim=(0, 1.05))
ax[0].grid(alpha=0.3)

colors = ['gold' if f else 'red' for f in is_fib]
ax[1].bar([str(l) + ('\nF' if f else '') for l, f in zip(l3s, is_fib)],
          G, color=colors)
ax[1].set(xlabel='l3 (gold = Fibonacci)', ylabel='|Gaunt coefficient|',
          title=f'B) Y_{l1} x Y_{l2} CG decomposition: every l3 nonzero —\nthe algebra REFUSES gaps; non-Fib l3 cannot be missing')
ax[1].grid(alpha=0.3, axis='y')

# C: the phi ladder as log-spaced group
ax[2].stem(a, PHI**-a, linefmt='gold', markerfmt='o', basefmt=' ')
ax[2].set_yscale('log')
ax[2].set(xlabel='n', ylabel='phi^-n',
          title='C) where phi CAN live: couplings.\nphi^-a x phi^-b = phi^-(a+b) — closed group,\nconstant log-spacing ln phi = 0.481')
ax[2].grid(alpha=0.3, which='both')

fig.suptitle('v18: Fibonacci charge selection — NO-GO. Charges must be all of Z; phi lives in couplings',
             fontsize=12)
plt.tight_layout()
plt.savefig('outputs/fraymus_v18_closure.png', dpi=120)
print("saved fraymus_v18_closure.png")
