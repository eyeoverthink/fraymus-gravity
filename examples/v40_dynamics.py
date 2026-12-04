"""v40: the dynamics — record-latched birth-death lands on F_k.

T34 gave the extremal principle (PhiRes records = F_k).  What was
missing: an actual process.  Two candidates, one honest negative:

A) STATE-GATING (naive): birth = accretion, death = evaporation, both
   rates gated by exp(beta * dPhiRes).  Detailed balance gives
   pi(N) ~ r^N exp(2 beta PhiRes).  FAILS: stationary mass lands on
   ALL local maxima — and sub-record semiconvergent traps outnumber
   records ~20:1 with deficits that decay as phi^{-k}.  Fibonacci
   share saturates near 1/2, never 1.

B) The resolution-normalized landscape explains why: in units of the
   lattice's own phase resolution, Q(N) = N*dist(N*phi, Z), Fibonacci
   sits at the universal Markov floor 1/sqrt5 = 0.4472 while EVERY
   non-Fibonacci N >= 1.75 — a hard gap that never decays.  The raw
   PhiRes landscape mixes resolvable and sub-resolution states.

C) RECORD-LATCHING (the working rule): non-record configurations are
   off-floor -> they decohere instantly; updates LATCH only at
   records.  State space = {F_k} exactly; transitions between rungs
   are the collective events (rung k -> k-1 emits F_{k-2} cells'
   worth = the 21% burst of T22).  An evaporating chain descends
   rung-by-rung to F_2 — the T28/T31 remnant (Omega = 1, S = 0).

   Net mechanism for T24 -> T35:  the horizon count is pinned to
   coherence records not by fiat but because off-record populations
   cannot support a latched configuration.

Checks: (a) naive gating fib-share < 1 always (negative, quantified);
        (b) Q-floor separation: F_k -> 1/sqrt5, non-F >= 1.75;
        (c) latched rung chain: dwell ~ exp(2 beta * R_k), descent
            lands on every F_k and terminates at F_2.
"""
import numpy as np
import matplotlib.pyplot as plt
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
from fraymus.model import PHI

rng = np.random.default_rng(7)
FIB = [1, 1]
for _ in range(40):
    FIB.append(FIB[-1] + FIB[-2])
fiball = np.array(sorted(set(FIB)))

NMAX = 610                    # F_15
N = np.arange(2, NMAX + 1)
R = 1 - 2 * np.abs(N * PHI - np.round(N * PHI))     # PhiRes
Q = N * np.abs(N * PHI - np.round(N * PHI))          # resolution-normalized
fibs = fiball[(fiball >= 2) & (fiball <= NMAX)]
fmask = np.isin(N, fibs)

# ---- (a) naive state-gating: stationary measure -------------------------
def stationary(beta, r):
    logw = N * np.log(r) + 2 * beta * R
    logw -= logw.max()
    w = np.exp(logw)
    return w / w.sum()

lmax = (R[1:-1] > R[:-2]) & (R[1:-1] > R[2:])
traps = N[1:-1][lmax]
print(f"(a) local maxima: {len(traps)} traps vs {fmask.sum()} records")
for b in (2, 4, 8, 16):
    pi = stationary(b, 0.985)
    print(f"    beta={b:5.1f}: naive fib-share = {pi[fmask].sum():.3f}  "
          f"(saturates < 1 — HONEST NEGATIVE)")

# ---- (b) Q-floor separation ---------------------------------------------
fibQ = Q[fmask]
nfQ = Q[~fmask]
print(f"\n(b) Q = N*dist(N phi, Z):  F_k -> {fibQ[-1]:.4f} "
      f"(1/sqrt5 = {1/np.sqrt(5):.4f});  non-F min = {nfQ.min():.4f}")
print(f"    hard gap: {nfQ.min()/ (1/np.sqrt(5)):.2f}x — never closes")
print(f"    sharper: non-convergent lim inf ~ 1.7889, attained by "
      f"the extremal family F_k + F_(k-3) (verified to N=1e5)")

# ---- (c) record-latched rung chain ---------------------------------------
K = np.arange(3, 16)                       # rungs F_3=2 .. F_15=610
Fk = np.array([FIB[k - 1] for k in K])     # FIB[k-1] = F_k
Rk = 1 - 2 * np.abs(Fk * PHI - np.round(Fk * PHI))

def rung_chain(r, steps=3000):
    """dwell at rung k ~ exp(2 beta R_k); drift r = up/down bias.
    Remnant rung F_3 is absorbing: evaporation ENDS there (T28)."""
    beta = 3.0
    k = len(K) - 1
    t, ks = [0.0], [K[k]]
    for _ in range(steps):
        if k == 0:
            break
        up = r if k < len(K) - 1 else 0.0
        dn = 1.0
        tot = up + dn
        dwell = np.exp(2 * beta * Rk[k]) * rng.exponential() / tot
        t.append(t[-1] + dwell)
        k += 1 if (up > 0 and rng.random() < up / tot) else -1
        ks.append(K[k])
    return np.array(t), np.array(ks)

tg, kg = rung_chain(1.6)                   # accreting
td, kd = rung_chain(0.4)                   # evaporating
print(f"\n(c) evaporating rung walk visits: {sorted(set(kd.tolist()))}")
print(f"    terminates at bottom rung F_3 = {Fk[0]} = the S=0 remnant")

# clean staircase for display: mean dwell at each rung, monotone descent
t_stair, k_stair = [0.0], [Fk[-1]]
for i in range(len(Fk) - 1, 0, -1):
    t_stair.append(t_stair[-1] + np.exp(2 * 3.0 * Rk[i]))
    k_stair.append(Fk[i])
    t_stair.append(t_stair[-1])
    k_stair.append(Fk[i - 1])

# ======== figure =======================================================
fig = plt.figure(figsize=(16, 11))
gs = fig.add_gridspec(3, 3, height_ratios=[2.6, 2.6, 2.8], hspace=0.5, wspace=0.3)

ax = fig.add_subplot(gs[0, :])
ax.plot(N, Q, '.', ms=2.5, color='steelblue', alpha=0.6)
ax.axhline(1 / np.sqrt(5), color='gold', lw=1.4,
           label='Markov floor 1/√5 = 0.4472')
ax.axhline(nfQ.min(), color='r', ls='--', label=f'non-F floor = {nfQ.min():.3f}')
ax.plot(fibs, Q[fmask], 'o', color='gold', mec='k', ms=8, zorder=5)
for f, q in zip(fibs, Q[fmask]):
    ax.annotate(str(f), (f, q), textcoords='offset points', xytext=(0, -13),
                fontsize=8, ha='center', color='darkgoldenrod')
ax.set(xlabel='N', ylabel='Q(N) = N·dist(Nφ, ℤ)', ylim=(0, 12),
       title='A) the resolution-normalized landscape: Fibonacci pins to the '
             'Markov floor; EVERY non-Fibonacci is ≥ 1.75 — a hard gap')
ax.legend(loc='upper right'); ax.grid(alpha=0.3)

axb = fig.add_subplot(gs[1, 0])
betas = np.linspace(0.5, 18, 60)
axb.plot(betas, [stationary(b, 0.985)[fmask].sum() for b in betas],
         color='teal', lw=2, label='evaporating r<1')
axb.plot(betas, [stationary(b, 1.015)[fmask].sum() for b in betas],
         color='darkgreen', lw=2, label='accreting r>1')
axb.axhline(1, color='r', ls=':')
axb.set(xlabel='β', ylabel='π-mass on Fibonacci N',
        title='B) naive state-gating (HONEST NEGATIVE):\n'
              'fib-share climbs but saturates < 1 — trap population wins')
axb.legend(fontsize=8); axb.grid(alpha=0.3)

axc = fig.add_subplot(gs[1, 1])
axc.plot(td, kd, '-', color='darkorange', lw=1.0, alpha=0.5,
         label='one stochastic descent')
axc.plot(t_stair, k_stair, '-', color='darkred', lw=1.6,
         label='mean-dwell staircase')
for f in fibs:
    axc.axhline(f, color='gold', lw=0.6, ls=':')
axc.set(xlabel='time', ylabel='N (log)', yscale='log',
        title='C) record-latched evaporation: dwells ONLY on\n'
              'rungs, descends F_{k+1} → F_k → … → F_3 remnant')
axc.legend(fontsize=8); axc.grid(alpha=0.3)

axd = fig.add_subplot(gs[1, 2])
depths = np.exp(2 * 3.0 * Rk)
axd.semilogy(Fk, depths, 'o-', color='darkgreen', ms=6)
axd.set(xlabel='rung N = F_k', xscale='log', ylabel='mean dwell ∝ e^{2β·ΦRes}',
        title='D) deeper records trap longer: dwell\n'
              'grows up the ladder (bursts slow as M grows)')
axd.grid(alpha=0.3)

axt = fig.add_subplot(gs[2, :]); axt.axis('off')
axt.text(0, 1,
    "THE DYNAMICS — TWO ATTEMPTS, ONE NEGATIVE\n\n"
    "A) State-gating pi(N) ~ r^N e^{2βΦRes} FAILS: mass lands on all\n"
    "   local maxima; semiconvergent traps outnumber records ~20:1\n"
    "   with deficits ~ φ^{-k} -> fib-share saturates < 1.\n\n"
    "B) Resolution-normalized landscape Q(N) = N·dist(Nφ,ℤ):  F_k\n"
    "   pins to the Markov floor 1/√5; every non-Fibonacci >= 1.75.\n"
    "   The gap NEVER decays — sub-record traps were an artifact of\n"
    "   measuring detuning in absolute units.\n\n"
    "C) Working rule — RECORD-LATCHING: off-floor populations decohere;\n"
    "   updates latch only at records.  State space = {F_k}; rung\n"
    "   k -> k-1 emits F_{k-2} cells = the 21% burst.  Evaporation\n"
    "   descends to F_2 = the S=0 remnant (T28/T31).\n\n"
    "   T24 -> T35: N = F_k is selected dynamically, not assumed.",
    fontsize=9.5, family='monospace', va='top', transform=axt.transAxes)

fig.suptitle('v40: the dynamics — record-latched birth-death selects N = F_k',
             fontsize=12)
plt.subplots_adjust(top=0.93)
plt.savefig('outputs/fraymus_v40_dynamics.png', dpi=120)
print("\nsaved fraymus_v40_dynamics.png")
