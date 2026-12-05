"""v38: the T*M prefactor resolved — secant vs endpoint bookkeeping.

Open problem 8 (T22): emergent T*M = 0.04455 = 1.12 x Hawking 1/(8pi).

Resolution: T_k = dM/dS is a SECANT over one ladder rung, and v27
multiplied it by the endpoint mass M_k.  Hawking's 1/(8 pi M) is a
tangent.  The ratio depends entirely on WHERE in the burst interval
the mass is evaluated:

    endpoint M_k:        ratio -> 2 phi^2 (1 - phi^-1/2) = 1.1197
    endpoint M_{k-1}:    ratio -> 0.8803   (Hawking bracketed between)
    geometric mean:      ratio -> 0.9928
    entropy midpoint:    ratio -> 1.0071
    mean-value point:    ratio = 1.0000 exactly (MVT)

Since S = A/4 - 2 ln D is a smooth curve in the continuum limit
(T21/T31), the mean value theorem guarantees a point M* in each rung
where secant = tangent:  M* = dS/(8 pi dM) = 0.8931 M_k, between the
geometric (0.887) and entropy-midpoint (0.899) prescriptions — so ANY
reasonable midpoint convention lands within ~1% of Hawking.  The 12%
was an evaluation-point artifact. For the smooth entropy
S = 4 pi M^2 - 2 ln D, M* is precisely the arithmetic mean mass.
The residual ~0.7% compares other choices of evaluation mass.
"""
import numpy as np
import matplotlib.pyplot as plt
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
from fraymus.model import PHI

FIB = [1, 1]
for _ in range(200):
    FIB.append(FIB[-1] + FIB[-2])
F = np.array(FIB, float)
LNP = np.log(PHI)
H = 1 / (8 * np.pi)

k = np.arange(10, 60)
M = np.sqrt(F[k] * LNP / (4 * np.pi))
dM = M[1:] - M[:-1]
dS = F[k[1:] - 2] * LNP
T = dM / dS

conventions = {
    'endpoint M_k (v27)': M[1:],
    'endpoint M_{k-1}': M[:-1],
    'geometric mean': np.sqrt(M[1:] * M[:-1]),
    'entropy midpoint': np.sqrt((F[k[1:]] + F[k[1:] - 1]) / 2 * LNP / (4 * np.pi)),
    'mean-value M*': (M[1:] + M[:-1]) / 2,
}
print("T*M evaluated at different mass conventions:")
for name, mvec in conventions.items():
    r = (T * mvec)[-1] / H
    print(f"  {name:22s} T*M -> {(T*mvec)[-1]:.6f}   ratio {r:.4f}")

# mean-value mass offset
mv_frac = (conventions['mean-value M*'] / M[1:])[-1]
print(f"\nM*/M_k -> {mv_frac:.4f}   (geometric {PHI**-0.25:.4f}, "
      f"entropy-mid {np.sqrt(PHI/2):.4f})")

# closed-form endpoint ratios
print(f"\nendpoint ratio formula: 2 phi^2 (1-phi^-1/2) = "
      f"{2*PHI**2*(1-PHI**-0.5):.4f}")
print(f"lower endpoint:          2 phi^2 (phi^0.5-1)/phi^{{3/2}}... "
      f"measured {(T*M[:-1])[-1]/H:.4f}")

# ======== figure ==============================================================
fig = plt.figure(figsize=(16, 9))
gs = fig.add_gridspec(1, 3, wspace=0.3, width_ratios=[3, 3, 3.4])

ax = fig.add_subplot(gs[0])
colors = {'endpoint M_k (v27)': 'crimson', 'endpoint M_{k-1}': 'darkorange',
          'geometric mean': 'purple', 'entropy midpoint': 'teal',
          'mean-value M*': 'navy'}
for name, mvec in conventions.items():
    ax.plot(M[1:], (T * mvec) / H, 'o-', ms=3, color=colors[name],
            label=name)
ax.axhline(1, color='r', ls='--', lw=1)
ax.set(xscale='log', xlabel='M', ylabel='(T·M) / (1/8π)',
       title='A) T·M vs mass convention — Hawking = 1.0\n'
             'endpoints bracket it (1.12 / 0.88); midpoints hit it')
ax.legend(fontsize=7); ax.grid(alpha=0.3)

axb = fig.add_subplot(gs[1])
idx = k[1:]
for name, mvec in conventions.items():
    axb.plot(idx, (T * mvec) / H, 'o-', ms=3, color=colors[name], label=name)
axb.axhline(1, color='r', ls='--')
axb.set(xlabel='ladder index k', ylabel='ratio to Hawking',
        title='B) convergence along the ladder')
axb.legend(fontsize=7); axb.grid(alpha=0.3)

axt = fig.add_subplot(gs[2]); axt.axis('off')
axt.text(0, 1,
         "T·M PREFACTOR — RESOLVED (T33)\n\n"
         "v27 quoted T·M at the rung endpoint M_k:\n"
         "T_k = ΔM/ΔS is a secant; Hawking's\n"
         "1/(8πM) is a tangent.  The 12% gap is\n"
         "purely WHERE in the interval M sits.\n\n"
         f"endpoint M_k:      1.120\n"
         f"endpoint M_(k-1):  0.880\n"
         f"geometric mean:    0.993\n"
         f"entropy midpoint:  1.007\n"
         f"mean-value M*:     1.000 (exact, MVT)\n\n"
         "S = A/4 - 2 ln D is smooth -> the MVT\n"
         "point M* = ΔS/(8π ΔM) = 0.893 M_k exists\n"
         "in every rung.  Midpoint conventions\n"
         "bracket it to <1%. The differences measure\n"
         "the choice of evaluation mass.\n\n"
         "Open problem 8 closes as bookkeeping.",
         fontsize=9.5, family='monospace', va='top', transform=axt.transAxes)

fig.suptitle('v38: the T·M prefactor — secant vs endpoint bookkeeping',
             fontsize=12)
plt.savefig('outputs/fraymus_v38_tm.png', dpi=120)
print("\nsaved fraymus_v38_tm.png")
