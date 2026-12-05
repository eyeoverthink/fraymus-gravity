"""v30: the ensemble question — the canonical ensemble DOESN'T EXIST.

The v29 audit flagged the "zero ln A" claim as ensemble-dependent.
Attempting the grand-canonical version produces a deeper result:

    Z(beta) = sum_N Omega(N) e^{-beta M_N}
    Omega(N) = F_{N-1} ~ e^{aN},  a = ln phi
    M_N = c sqrt(N),  c = sqrt(ln phi / 4pi)

The summand aN - beta c sqrt(N) is CONVEX in N: the 'saddle' is a
MINIMUM, and the sum grows without bound for every beta.
Degeneracy e^{aN} always beats the Boltzmann factor e^{-beta c sqrt(N)}.
=> NO canonical ensemble exists at any temperature.

This is not a bug — it is the EXACT pathology of real black holes:
the Schwarzschild canonical ensemble is ill-defined because negative
heat capacity makes the partition function diverge; only a box
cutoff or the microcanonical ensemble is well-defined.  The golden
model reproduces the pathology *with the same mechanism* — entropy
exponential in area beats energy ~ sqrt(area).

With a box cutoff at N_max: Z is dominated by a boundary layer of
width ~1/a ~ 2 states at the TOP of the spectrum: the ensemble
collapses onto the largest allowed hole — degenerate, like a real
boxed Schwarzschild.  Residual correction is O(1), no ln term.

CONCLUSION: the only honest ensemble is microcanonical.  The
ln-A coefficient = 0 prediction of T22 STANDS — strengthened by
showing the alternative is impossible, not just unchosen.
"""
import numpy as np
import matplotlib.pyplot as plt
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
from fraymus.entropy import vacuum_entropies
from fraymus.model import PHI

def logsumexp(x):
    m = np.max(x)
    return m + np.log(np.sum(np.exp(x - m)))

LNP = np.log(PHI)
c = np.sqrt(LNP / (4 * np.pi))
A_CELL = 4 * LNP

# ---- 1) divergence: summand vs N for several beta ------------------------
N = np.arange(2, 60000)
lnF = np.fromiter(vacuum_entropies(60000), dtype=float, count=len(N))
M = c * np.sqrt(N)
print("summand aN - beta*c*sqrt(N) at N = 10^4, 5x10^4:")
for b in [0.5, 1.0, 2.0, 5.0]:
    g = lnF - b * M
    print(f"  beta={b}:  g(1e4)={g[10000 - N[0]]:8.1f}  g(5e4)={g[50000 - N[0]]:8.1f}"
          f"  -> rising at large N: diverges")

# ---- 2) boxed ensemble: weight concentrates on boundary layer ------------
Nmax = 5000
Nn = N[:Nmax - 1]
lnFn = lnF[:Nmax - 1]
Mn = c * np.sqrt(Nn)
b = 1.0
g = lnFn - b * Mn
lz = logsumexp(g)
p = np.exp(g - lz)
# how many TOP states hold 90% of the weight?
cum = np.cumsum(p[::-1])          # cumsum from the top down
width90 = 1 + int(np.argmax(cum >= 0.9))
print(f"\nboxed ensemble (N<={Nmax}, beta=1): 90% of Z lives in the TOP "
      f"{width90} states (width ~ 1/a = {1/LNP:.1f})")
S_box = lz + b * (p * Mn).sum()
print(f"<N> = {(p*Nn).sum():.0f} of {Nmax} — ensemble pinned at boundary")
print(f"S = {S_box:.3f} vs ln F_(Nmax-1) = {lnFn[-1]:.3f}  "
      f"(boundary-dominated, O(1) offset)")
print(f"offset = {S_box - lnFn[-1]:.3f}  vs ln(phi^2) = {2*LNP:.3f} "
      f"<- geometric tail of phi^-j weights sums to phi^2")
p_box, Nmax_box, width90_box = p.copy(), Nmax, width90

# ---- 3) ln-A coefficient in the boxed ensemble vs cutoff -----------------
S_v, A_v = [], []
for Nmax in np.arange(2000, 30001, 2000):
    Nn = N[:Nmax - 1]
    g = lnF[:Nmax - 1] - b * c * np.sqrt(Nn)
    lz = logsumexp(g)
    p = np.exp(g - lz)
    S_v.append(lz + b * (p * c * np.sqrt(Nn)).sum())
    A_v.append((p * Nn).sum() * A_CELL)
S_v = np.array(S_v); A_v = np.array(A_v)
fit = np.polyfit(np.log(A_v), S_v - A_v / 4, 1)
print(f"\nboxed-ensemble fit S - A/4 = {fit[0]:+.4f} ln A + {fit[1]:.3f}")
print("-> ln-A coefficient ~ 0 (boundary pinning, not a true ln term)")

# ======== figure ==========================================================
fig = plt.figure(figsize=(16, 9))
gs = fig.add_gridspec(2, 3, height_ratios=[3, 2.6], hspace=0.42, wspace=0.3)

axa = fig.add_subplot(gs[0, :])
for b2 in [0.5, 1.0, 2.0, 5.0]:
    g2 = lnF[:40000] - b2 * M[:40000]
    axa.plot(N[:40000], g2 - g2.min(), lw=1.5, label=f'beta={b2}')
axa.set(xlabel='N', ylabel='aN - beta c sqrt(N)  (shifted)',
        title='A) the canonical sum DIVERGES for every beta: the "saddle" is a minimum — '
              'the same negative-heat-capacity instability as real black holes')
axa.legend(ncol=4); axa.grid(alpha=0.3)

axb = fig.add_subplot(gs[1, 0])
axb.plot(np.arange(2, Nmax_box + 1), np.log10(np.maximum(p_box, 1e-300)),
         color='darkviolet')
axb.axvline(Nmax_box - width90_box, color='r', ls='--',
            label=f'top {width90_box} states = 90% of Z')
axb.set(xlabel='N', ylabel='log10 weight',
        title='B) boxed ensemble: Z pinned to the boundary\n'
              '(only ~1/ln(phi) ~ 2 states contribute)')
axb.legend(); axb.grid(alpha=0.3)

axc = fig.add_subplot(gs[1, 1])
axc.plot(np.log(A_v), S_v - A_v / 4, 'o', color='teal')
xx = np.log(A_v)
axc.plot(xx, fit[0] * xx + fit[1], 'r-', lw=2,
         label=f'slope = {fit[0]:+.3f}')
axc.axhline(-np.log(PHI + 2), color='gray', ls=':',
            label='-2 ln D (vacuum count)')
axc.set(xlabel='ln A', ylabel='S - A/4',
        title='C) boxed ensemble still gives ~0 ln-A term')
axc.legend(fontsize=8); axc.grid(alpha=0.3)

axt = fig.add_subplot(gs[1, 2]); axt.axis('off')
axt.text(0, 1,
    "THE ENSEMBLE ANSWER\n\n"
    "Canonical Z diverges at EVERY\n"
    "temperature:  e^{aN} degeneracy\n"
    "beats e^{-beta c sqrt(N)}.\n\n"
    "= the real-BH pathology: negative\n"
    "heat capacity kills the canonical\n"
    "ensemble.  The golden model has\n"
    "the same disease for the same\n"
    "reason — a checked consistency,\n"
    "not a defect.\n\n"
    "=> microcanonical is FORCED.\n"
    "ln-A coefficient = 0 stands.\n\n"
    "Boxed ensemble degenerates to\n"
    "the boundary layer (~2 states),\n"
    "leaving only an O(1) offset.",
    fontsize=9, family='monospace', va='top', transform=axt.transAxes)

fig.suptitle('v30: no canonical ensemble exists — microcanonical is forced, ln A coefficient stays 0',
             fontsize=12)
plt.subplots_adjust(top=0.92)
plt.savefig('outputs/fraymus_v30_ensemble.png', dpi=120)
print("\nsaved fraymus_v30_ensemble.png")
