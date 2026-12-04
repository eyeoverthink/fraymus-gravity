"""v39: record-resonance stationarity — why N = F_k.

Open problem 7 (T24): lattice uniformity does not select Fibonacci N;
the mass ladder / 21% bursts / T*M theorems are CONDITIONAL on it.

Candidate mechanism — extremal selection, not dynamics:

    The library's own resonance primitive
        PhiRes(N) = 1 - 2*dist(N*phi, Z)
    measures how phase-coherent a golden lattice of N cells is.
    The continued-fraction theorem (best approximants of the 2nd kind):
    among all N < F_{k+1}, dist(N*phi, Z) is MINIMIZED at N = F_k.

    => PhiRes(N) is a zig-zag sequence whose RECORD HIGHS sit exactly
       on the Fibonacci numbers.  Any relaxation that monotonically
       increases lattice coherence stalls at a record => the horizon
       count is selected to be F_k.

    Exact residuals: F_k*phi - F_{k+1} = (-1)^{k+1} phi^{-k}
    — same family as T29's +-phi^{-2N} ring residual and T31's Binet
    detuning.  One mechanism, three appearances.

Honest scope: this is a stationarity (extremal) principle.  A full
dynamical rule that lands on the records is still open — but "the
horizon count extremizes PhiRes" is now a well-posed statement, and
it picks out EXACTLY the Fibonacci ladder, not a superset
(non-F_k semiconvergents like N=10 score high but are never records).

Checks: (a) records of PhiRes over N=1..F_17-1 = {F_k} exactly;
        (b) PhiRes(F_k) = 1 - 2 phi^{-k} to float64;
        (c) for all N < F_{k+1}: PhiRes(N) <= PhiRes(F_k)  (best
            approximant property, verified exhaustively);
        (d) accepted-set contamination: semiconvergents pass a fixed
            threshold but are never records — threshold gating is NOT
            sufficient, record-taking is.
"""
import numpy as np
import matplotlib.pyplot as plt
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
from fraymus.model import PHI

FIB = [1, 1]
for _ in range(40):
    FIB.append(FIB[-1] + FIB[-2])
F = np.array(FIB)

NMAX = FIB[17] - 1              # N < F_17 = 1597
N = np.arange(1, NMAX + 1)

# ---- PhiRes and records ------------------------------------------------
dist = np.abs(N * PHI - np.round(N * PHI))
phires = 1 - 2 * dist

rec = np.maximum.accumulate(phires)
is_rec = phires == rec
recs = N[is_rec]
fiball = np.array(sorted(set(FIB)))          # unique F_k (drops the dup F_1=F_2)
fibs = fiball[fiball <= NMAX]
print(f"records of PhiRes, N=1..{NMAX}: {recs.tolist()}")
print(f"Fibonacci numbers in range:     {fibs.tolist()}")
print("exact match:", recs.tolist() == fibs.tolist())

# (b) exact residual — FIB[i] = F_{i+1} for i>=1 gives unique F_2,F_3,...
ii = np.arange(1, 40)                        # unique Fibonacci index i >= 1
Fu = np.array([FIB[i] for i in ii], float)
det = np.abs(Fu * PHI - np.round(Fu * PHI))
theory = PHI ** (-(ii + 1))
print(f"\ndist(F_k*phi, Z) vs phi^-k: max err {np.max(np.abs(det - theory)):.3e}")

# (c) best-approximant property: for N < F_{k+1}, PhiRes(N) <= PhiRes(F_k)
ok = True
for i in range(2, 17):
    band = phires[:FIB[i + 1] - 1]          # N = 1..F_{k+1}-1
    if band.max() != phires[FIB[i] - 1]:
        ok = False
print(f"best-approximant check (N<F_(k+1) => PhiRes<=PhiRes(F_k)): {ok}")

# (d) threshold contamination: how many non-Fibonacci pass gate theta
fibset = set(fibs.tolist())
for th in (0.618, 0.8, 0.9, 0.99):
    acc = N[phires >= th]
    extra = [n for n in acc if n not in fibset]
    print(f"theta={th}: accepts {len(acc)} ({len(extra)} non-Fib, "
          f"e.g. {extra[:8]})")

# signed residual alternation
sgn = np.sign(Fu * PHI - np.round(Fu * PHI))
print(f"\nsign(F_k*phi - F_(k+1)) = {sgn[2:9].astype(int)} "
      f"(alternating — Lucas parity, cf. T29)")

# ======== figure =======================================================
fig = plt.figure(figsize=(16, 11))
gs = fig.add_gridspec(3, 3, height_ratios=[3, 2.6, 2.8], hspace=0.45, wspace=0.3)

ax = fig.add_subplot(gs[0, :])
ax.plot(N, phires, '.', ms=2.5, color='steelblue', alpha=0.6)
ax.plot(recs, phires[is_rec], 'o', color='gold', mec='k', ms=8, zorder=5,
        label='records = Fibonacci numbers')
for n, r in zip(recs, phires[is_rec]):
    ax.annotate(str(n), (n, r), textcoords='offset points', xytext=(0, 7),
                fontsize=8, ha='center', color='darkgoldenrod')
ax.plot(N, rec, color='crimson', lw=0.8, alpha=0.5)
ax.axhline(0.618, color='gray', ls=':', label='PhiRes gate 0.618')
ax.set(xlabel='N cells', ylabel='PhiRes(N) = 1 - 2·dist(Nφ, ℤ)',
       title='A) phase coherence vs cell count — record highs sit EXACTLY on F_k')
ax.legend(loc='lower right'); ax.grid(alpha=0.3)

axb = fig.add_subplot(gs[1, 0])
deficit = rec - phires                     # 0 iff N sets a record
axb.plot(N, deficit, '.', ms=2.5, color='steelblue', alpha=0.6)
axb.plot(recs, np.zeros_like(recs), 'o', color='gold', mec='k', ms=7,
         zorder=5, label='deficit = 0  <=>  N = F_k')
for n in recs[3:]:
    axb.annotate(str(n), (n, 0), textcoords='offset points', xytext=(0, -11),
                 fontsize=7.5, ha='center', color='darkgoldenrod')
axb.set(xlabel='N', ylabel='running record − PhiRes(N)',
        title='B) deficit below the record — touches zero\n'
              'ONLY at Fibonacci N (semiconvergents always below)')
axb.legend(loc='upper right', fontsize=8); axb.grid(alpha=0.3)

axc = fig.add_subplot(gs[1, 1])
ks = np.arange(2, 22)                    # det[j] is for k = j+2
axc.semilogy(ks, det[ks - 2], 'o', color='navy', label='dist(F_k φ, ℤ)')
axc.semilogy(ks, PHI ** (-ks), 'r--', label='φ^{−k}')
axc.semilogy(ks, PHI ** (-2 * ks), 'g:', label='φ^{−2k} (T29 residual)')
axc.set(xlabel='k', ylabel='detuning',
        title='C) dist(F_kφ,ℤ) = φ^{−k} exactly;\nsame residual family as T29/T31')
axc.legend(fontsize=8); axc.grid(alpha=0.3)

axd = fig.add_subplot(gs[1, 2])
ths = np.linspace(0.0, 0.999, 400)
nf = [np.sum(~np.isin(N[phires >= t], fibs)) for t in ths]
axd.plot(ths, nf, color='darkorange', lw=2)
axd.axvline(0.618, color='gray', ls=':')
axd.set(xlabel='PhiRes threshold θ', ylabel='# non-Fibonacci accepted',
        title='D) threshold gating alone admits impostors —\n'
              'record-taking (B) is the correct rule')
axd.grid(alpha=3 * 0.1)

axt = fig.add_subplot(gs[2, :]); axt.axis('off')
axt.text(0, 1,
    "RECORD-RESONANCE STATIONARITY\n\n"
    "Rule: the horizon count N is a RECORD HIGH of lattice coherence\n"
    "PhiRes(N) = 1 - 2·dist(Nφ, ℤ).  Best-approximant theorem:\n"
    "for all N < F_(k+1), PhiRes(N) <= PhiRes(F_k) — verified\n"
    f"exhaustively to N = {NMAX}.  Records = Fibonacci EXACTLY.\n\n"
    "Residual: F_k φ - F_(k+1) = (-1)^(k+1) φ^-k — alternating\n"
    "(Lucas parity), same family as T29's ±φ^(-2N) ring residual\n"
    "and T31's Binet detuning.  One mechanism, three appearances.\n\n"
    "Any coherence-increasing relaxation stalls at records => the\n"
    "stationary counts are F_k.  This is an EXTREMAL principle —\n"
    "a full dynamical derivation remains open (T24 upgraded).",
    fontsize=9.5, family='monospace', va='top', transform=axt.transAxes)

fig.suptitle('v39: record-resonance stationarity — PhiRes records select N = F_k exactly',
             fontsize=12)
plt.subplots_adjust(top=0.93)
plt.savefig('outputs/fraymus_v39_records.png', dpi=120)
print("\nsaved fraymus_v39_records.png")
