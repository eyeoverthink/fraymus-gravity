"""v31: the golden remnant — the information answer.

The evaporation cascade (v27, conditional on N = F_k) descends the
population ladder.  Where does it END?

Omega(N) = F_{N-1}  states for N tau-anyons fusing to vacuum.
    N = 1:  F_0 = 0   -> a lone tau can NEVER fuse to vacuum:
                         N=1 is not a state of the spectrum.
    N = 2:  F_1 = 1   -> tau x tau -> 1: exactly ONE state.

THE CASCADE HAS A FLOOR: the smallest hole is N = 2 cells,
Omega = 1, S = 0 — a UNIQUE microstate.

  * Both descents land there: Fibonacci jumps end at F_3 = 2;
    unrestricted descent reaches N = 2 anyway.
  * Remnant mass M_rem = sqrt(2 ln phi / 4 pi) ~ 0.277 (model units).
  * Final entropy S = 0: the remnant is a PURE state.

The toy's answer to the information problem: the radiation carried
out the entropy in golden quanta, and the final state is unique —
there is no degenerate remnant sector to hide information in.
(Page-curve check: radiated entropy catches the falling hole entropy
mid-descent — the turnover real Page curves require.)

Honest caveat: this is unitarity RESTORED BY CONSTRUCTION of the
counting (Omega -> 1), a worked example of a remnant resolution —
not a derivation that information survives.
"""
import numpy as np
import matplotlib.pyplot as plt
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
from fraymus.model import PHI

LNP = np.log(PHI)
A_CELL = 4 * LNP

_FIBT = [1, 1]
for _ in range(200):
    _FIBT.append(_FIBT[-1] + _FIBT[-2])
_FIBT = np.array(_FIBT, float)          # _FIBT[i] = F_{i+1}

def S_of(N):
    """ln F_{N-1}, EXACT (Binet fails at small n: F_1 = 1 -> S = 0)."""
    N = np.asarray(N, int)
    out = np.zeros(np.shape(N), float)
    m = N >= 2
    out[m] = np.log(_FIBT[N[m] - 2])
    return float(out) if out.ndim == 0 else out

def M_of(N):
    return np.sqrt(np.asarray(N, float) * LNP / (4 * np.pi))

# ---- the descent ---------------------------------------------------------
N0 = 60
fib = [n for n in [1,1,2,3,5,8,13,21,34,55,89] if n <= N0]  # Fibonacci pops <= 60
path_fib = [n for n in sorted(fib) if n >= 2]              # 2,3,5,...,55
path_all = list(range(N0, 1, -1))                          # 60,59,...,2

M0, S0 = M_of(N0), S_of(N0)
Mrem = M_of(2)
print(f"initial: N={N0}, M={M0:.2f}, S={S0:.2f}")
print(f"remnant: N=2, Omega=1, S=0, M_rem={Mrem:.4f} "
      f"({Mrem/M0:.4f} of initial mass)")
print(f"mass radiated: {1-Mrem/M0:.3f} of initial")
print(f"Fibonacci cascade: {len(path_fib)-1} bursts; all-N: {len(path_all)-1} steps")

# Page curve (radiation carries lost entropy): S_rad = S0 - S(N)
desc = np.array(path_fib[::-1])                            # 55 -> 2 descending
S_fib = S_of(desc);  Srad_fib = S0 - S_fib
S_all = S_of(np.array(path_all));  Srad_all = S0 - S_all
page_i = np.argmin(np.abs(S_fib - Srad_fib))
print(f"\nPage point (Fibonacci): after burst {page_i}, "
      f"N={desc[page_i]}, S_BH=S_rad={S_fib[page_i]:.1f}")
print(f"radiated entropy at end = {Srad_all[-1]:.2f} = initial S0 = {S0:.2f}"
      f"  (all entropy accounted)")

# ---- figure ---------------------------------------------------------------
fig = plt.figure(figsize=(16, 9))
gs = fig.add_gridspec(2, 3, height_ratios=[3, 2.6], hspace=0.42, wspace=0.3)

axa = fig.add_subplot(gs[0, :])
Nn = np.arange(2, N0 + 1)
axa.plot(M_of(Nn), S_of(Nn), color='teal', lw=2,
         label='S(M) = ln F_{N-1}  (all N)')
axa.plot(M_of(path_fib), S_of(np.array(path_fib)), 'o-', color='gold',
         ms=6, label='Fibonacci ladder states')
axa.plot(Mrem, 0, 'r*', ms=22, zorder=5,
         label=f'REMNANT: N=2, Omega=1, S=0, M={Mrem:.3f}')
axa.annotate('cascade floor', (Mrem, 0), textcoords='offset points',
             xytext=(30, 25), color='r',
             arrowprops=dict(arrowstyle='->', color='r'))
axa.set(xlabel='M', ylabel='S', title='A) evaporation descends to a UNIQUE final state: '
        'Omega(2) = F_1 = 1,  S = 0')
axa.legend(); axa.grid(alpha=0.3)

axb = fig.add_subplot(gs[1, 0])
Ns = np.arange(1, 13)
omeg = np.array([0, 1, 1, 2, 3, 5, 8, 13, 21, 34, 55, 89])   # F_{N-1}
cols = ['crimson' if o == 0 else ('gold' if o == 1 else 'steelblue')
        for o in omeg]
axb.bar(Ns, omeg, color=cols, edgecolor='k', lw=0.5)
axb.set(xlabel='N anyons', ylabel='Omega = F_{N-1}', yscale='log',
        title='B) the Hilbert-space floor:\nN=1 impossible (F_0=0), N=2 unique (F_1=1)')
axb.grid(alpha=0.3, which='both')

axc = fig.add_subplot(gs[1, 1])
steps_f = np.arange(len(path_fib))
axc.plot(steps_f, S_fib, 'o-', color='teal', label='S_BH remaining')
axc.plot(steps_f, Srad_fib, 's--', color='darkorange', label='S radiated')
axc.axvline(page_i, color='r', ls=':', label='Page point')
axc.set(xlabel='burst index (Fibonacci cascade)', ylabel='S',
        title='C) golden Page curve: radiation entropy overtakes\n'
              'hole entropy mid-cascade, totals S0 exactly')
axc.legend(fontsize=8); axc.grid(alpha=0.3)

axt = fig.add_subplot(gs[1, 2]); axt.axis('off')
axt.text(0, 1,
    "THE GOLDEN REMNANT\n\n"
    f"N=2, Omega=1, S=0\n"
    f"M_rem = {Mrem:.3f} (sqrt(2 ln phi / 4pi))\n"
    f"= {Mrem/M0*100:.1f}% of the initial mass\n\n"
    "tau is self-dual (C = S^2 = I):\n"
    "tau x tau -> 1 is ALLOWED, so no\n"
    "topological charge is stranded.\n\n"
    "Information: the final state is\n"
    "UNIQUE — nothing left ambiguous.\n"
    "Entropy exited as golden quanta;\n"
    "radiated total = S0 exactly.\n\n"
    "CAVEAT: unitarity restored by\n"
    "construction of the counting —\n"
    "a worked example of a remnant\n"
    "resolution, not a proof.",
    fontsize=9, family='monospace', va='top', transform=axt.transAxes)

fig.suptitle('v31: the golden remnant — evaporation ends at a unique zero-entropy state',
             fontsize=12)
plt.subplots_adjust(top=0.92)
plt.savefig('outputs/fraymus_v31_remnant.png', dpi=120)
print("\nsaved fraymus_v31_remnant.png")
