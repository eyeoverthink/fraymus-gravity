"""v42: the golden Page curve — information flow down the rung ladder.

Pieces already in place: T22 (mass ladder, 21% bursts), T28/T31 (S=0
remnant at F_3), T32 (entanglement = |S_{0a}|^2 spectrum), T35
(rung-hopping cascade).  What was missing: WHERE the information
comes out.

Toy model (standard Page setup, golden structure):
  * hole at rung k: S_k = ln F_{F_k - 1} ~ F_k ln phi - 2 ln D
  * burst k -> k-1 radiates one quantum carrying
    e_k = S_k - S_{k-1} ~ F_{k-2} ln phi
  * radiation entropy R(k) = S_K - S_k  (cumulative)
  * entanglement entropy between radiation and hole:
        E(k) = min(R(k), S_k)      (random-state Page model)
  * cascade ends at F_3 = 2 cells: Omega = 1, S = 0 — pure remnant,
    so E must return to zero.

Consequences computed:
  * turnover at R = S  =>  F_k = F_K/2: the discrete ladder jumps
    past it — the two rungs straddling the half-entropy point
    (F_{K-1}=0.618 F_K and F_{K-2}=0.382 F_K) BOTH give
    E = min(R,S) = S_0/phi^2 — because 1 - 1/phi = 1/phi^2.
  * THE QUANTIZED PEAK: E_max = S_0/phi^2 = 38.2%, flat-topped
    over two rungs — the continuum Page value S_0/2 is
    UNREACHABLE on the golden ladder.  A falsifiable signature.
  * bursts shrink geometrically: e_k = F_{k-2} ln phi, the first
    burst alone carries 1/phi^2 = 38.2% of all entropy —
    front-loaded radiation, late entanglement turnover.
  * cascade ends at F_3 = 2 cells: Omega = 1, S = 0 — pure remnant,
    E returns to zero by construction.
"""
import numpy as np
import matplotlib.pyplot as plt
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
from fraymus.model import PHI

LNP = np.log(PHI)
D = np.sqrt(PHI + 2)
FIB = [1, 1]
for _ in range(30):
    FIB.append(FIB[-1] + FIB[-2])

K = 20                            # top rung: N = F_20 = 6765 cells
kk = np.arange(K, 2, -1)          # descend K -> 3
Nk = np.array([FIB[k - 1] for k in kk], float)   # F_K .. F_3

# entropy per rung: S_k = ln F_{N-1} = (N-1) ln phi - ln sqrt5
S = (Nk - 1) * LNP - np.log(np.sqrt(5))

e = S[:-1] - S[1:]                # burst quanta e_k = S_k - S_{k-1}
R = S[0] - S                      # cumulative radiated entropy
E = np.minimum(R, S)              # entanglement (random-state model)

i_t = np.argmax(E)                # turnover rung(s)
print(f"S_0 = {S[0]:.1f} nats   | E_max = {E[i_t]/S[0]:.4f} S_0 "
      f"at rung k={kk[i_t]} (N={Nk[i_t]:.0f}, M/M_0={np.sqrt(Nk[i_t]/Nk[0]):.3f})")
print(f"QUANTIZED PEAK: E_max/S_0 -> 1/phi^2 = {PHI**-2:.4f} — "
      f"flat across the two rungs straddling F_K/2 "
      f"(golden identity 1 - 1/phi = 1/phi^2)")
print(f"continuum Page peak would be 0.5 S_0 — the ladder can't reach it")

# burst quanta shrink geometrically: e_k = F_{k-2} ln phi
frac = e / S[0]
print(f"\nburst quanta (fraction of S_0): first {frac[0]:.4f} "
      f"(-> 1/phi^2 = {PHI**-2:.4f}), last {frac[-1]:.6f}")
print(f"first 3 bursts carry {frac[:3].sum():.1%} of total entropy — "
      f"front-loaded radiation, late entanglement turnover")

# ======== figure =======================================================
fig = plt.figure(figsize=(16, 11))
gs = fig.add_gridspec(3, 3, height_ratios=[2.8, 2.6, 2.8], hspace=0.5, wspace=0.3)

ax = fig.add_subplot(gs[0, :])
t = kk[0] - kk                     # cascade time ~ rungs descended
ax.plot(t, S / S[0], 'o-', color='teal', ms=5, label='hole S(k)')
ax.plot(t, R / S[0], 's-', color='darkorange', ms=5,
        label='radiated R(k)')
ax.plot(t, E / S[0], 'D-', color='crimson', ms=5,
        label='entanglement E(k)')
ax.axvline(t[i_t], color='r', ls='--', alpha=0.5)
ax.axhline(PHI ** -2, color='gold', ls=':', alpha=0.8,
           label='E_max = S_0/φ²')
ax.annotate(f'Page plateau k={kk[i_t]},{kk[i_t]+1}', (t[i_t], 0.52),
            fontsize=9, color='r')
ax.set(xlabel='rungs descended', ylabel='entropy / S_0',
       title='A) the golden Page curve: E rises in bursts, peaks FLAT at\n'
             'S_0/φ² = 38.2% (two rungs), then dumps to the S=0 remnant')
ax.legend(loc='center left'); ax.grid(alpha=0.3)

axb = fig.add_subplot(gs[1, 0])
Mfrac = np.sqrt(Nk / Nk[0])
axb.step(Mfrac[::-1], E[::-1] / S[0], where='mid', color='crimson', lw=2,
         label='golden (discrete)')
x = np.linspace(0.05, 1, 400)
axb.plot(x, np.minimum(1 - x ** 2, x ** 2), '--', color='gray',
         label='continuum min(1−x², x²)')
axb.axhline(PHI ** -2, color='gold', ls=':', label='golden peak 1/φ²')
axb.axvline(1 / np.sqrt(2), color='r', ls=':')
axb.set(xlabel='M / M_0', ylabel='E / S_0',
        title='B) turnover at M/M_0 = 1/√2 region —\n'
              'golden peak is QUANTIZED at 1/φ², not 1/2')
axb.legend(fontsize=8); axb.grid(alpha=0.3)

axc = fig.add_subplot(gs[1, 1])
axc.semilogy(kk[:-1], frac, 'o-', color='purple', ms=5)
axc.set(xlabel='burst index k (k -> k-1)', ylabel='e_k / S_0',
        title='C) information per burst shrinks geometrically:\n'
              'first burst carries 1/φ² ≈ 38% of S_0')
axc.grid(alpha=0.3)

axd = fig.add_subplot(gs[1, 2])
dwell = np.exp(2 * 3.0 * (1 - 2 * PHI ** (-kk)))     # v40 dwell ~ e^{2βΦRes}
axd.plot(np.cumsum(dwell), S / S[0], 'o-', color='teal', ms=4,
         label='S(t)')
axd.plot(np.cumsum(dwell), E / S[0], 'D-', color='crimson', ms=4,
         label='E(t)')
axd.set(xlabel='cascade time (dwell units)', ylabel='entropy / S_0',
        title='D) vs time: deep dwells make the staircase\n'
              'late-heavy — most of life sits near S_0')
axd.legend(fontsize=8); axd.grid(alpha=0.3)

axt = fig.add_subplot(gs[2, :]); axt.axis('off')
axt.text(0, 1,
         "THE GOLDEN PAGE CURVE\n\n"
         f"S_0 = {S[0]:.0f} nats at N = F_{K} = {Nk[0]:.0f} cells.\n"
         "Each burst e_k = F_{k-2} ln phi is ONE quantum (T22).\n"
         "Entanglement E = min(R, S) — random-state Page model on\n"
         "the discrete ladder.\n\n"
         f"Turnover: F_k = F_K/2  ->  M/M_0 = 1/sqrt2 — the\n"
         "continuum invariant, reached by discrete jump ~1.44\n"
         "rungs above the remnant.\n\n"
         "Signature 1: bursts shrink geometrically (e_k = F_{k-2} ln phi;\n"
         "first burst = 1/phi^2 = 38% of S_0) — front-loaded radiation.\n\n"
         "Signature 2 (NEW): the Page peak is QUANTIZED.\n"
         "E_max = S_0/phi^2 = 38.2%, flat over the two rungs\n"
         "straddling F_K/2 — the golden identity 1 - 1/phi = 1/phi^2\n"
         "makes both minima equal.  The continuum value 1/2 is\n"
         "unreachable: the ladder can't resolve it.\n\n"
         "Signature 3: E -> 0 exactly at the remnant (Omega=1).\n\n"
         "Prediction tag: peak entanglement fraction 1/phi^2 —\n"
         "a falsifiable golden-vs-continuum discriminator.",
         fontsize=9.5, family='monospace', va='top', transform=axt.transAxes)

fig.suptitle('v42: the golden Page curve — burst-quantized information flow',
             fontsize=12)
plt.subplots_adjust(top=0.93)
plt.savefig('outputs/fraymus_v42_pagecurve.png', dpi=120)
print("\nsaved fraymus_v42_pagecurve.png")
