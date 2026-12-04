"""v16: why everything settles at 2*sqrt(2) — the Tsirelson bound.

CHSH:  S = E(a,b) + E(a,b') + E(a',b) - E(a',b')
  classical hidden variables : |S| <= 2
  quantum mechanics          : |S| <= 2*sqrt(2)  <- THE settling point
  no-signalling algebra      : |S| <= 4

The Fraymus w-fiber IS a hidden variable: sampling binary outcomes
A(a,w) = sign(cos(w - a)) over a shared w ~ S^1 gives the classical
linear correlator  E(delta) = -(1 - 2|delta|/pi).  Bell's theorem caps
it at 2.  The quantum singlet gives E(delta) = -cos(delta), whose
correlator vector norm is the diagonal of the unit square -> 2*sqrt(2).

So the 2-sqrt(2) attractor = maximal incompatibility: the largest
correlation consistent with unit-vector (Hilbert-space) structure.
And the v15 dimensionality theorem strikes again: a 1-D shared
coordinate can only produce the linear correlator — never the cosine.
"""
import numpy as np
import matplotlib.pyplot as plt

rng = np.random.default_rng(7)
W = rng.uniform(0, 2 * np.pi, 200000)      # the shared hidden variable

def E_fraymus(d):
    """Correlator of the compact-fiber sign model — sampled, not assumed."""
    a, b = 0.0, d
    A = np.sign(np.cos(W - a))
    B = -np.sign(np.cos(W - b))
    return (A * B).mean()

def chsh(Efun, a, ap, b, bp):
    return (Efun(abs(a - b)) + Efun(abs(a - bp)) +
            Efun(abs(ap - b)) - Efun(abs(ap - bp)))

E_lin = lambda d: -(1 - 2 * np.minimum(d, np.pi) / np.pi)
E_cos = lambda d: -np.cos(d)

# ---------- sample the Fraymus correlator (verify it's the linear one) ---
dgrid = np.linspace(0, np.pi, 25)
E_samp = np.array([E_fraymus(d) for d in dgrid])

# ---------- symmetric family  S(theta) = |3E(t) - E(3t)| ----------------
th = np.linspace(0.01, np.pi - 0.01, 2000)
S_lin = np.abs(3 * E_lin(th) - E_lin(3 * th % np.pi))
S_cos = np.abs(3 * np.cos(th) + np.cos(3 * th))      # 3E - E(3t), E=-cos

# ---------- full 4-angle random search ----------
NTR = 40000
ang = rng.uniform(0, np.pi, (NTR, 4))
S_classical = np.abs(chsh(E_lin, ang[:, 0], ang[:, 1], ang[:, 2], ang[:, 3]))
S_quantum = np.abs(chsh(E_cos, ang[:, 0], ang[:, 1], ang[:, 2], ang[:, 3]))
S_fraymus = np.abs(chsh(lambda d: -(1 - 2 * np.minimum(d, np.pi) / np.pi),
                        ang[:, 0], ang[:, 1], ang[:, 2], ang[:, 3]))

# ---------- 2-qubit operator check: ||B|| on the singlet ----------
sx = np.array([[0, 1], [1, 0]], complex)
sz = np.array([[1, 0], [0, -1]], complex)
singlet = np.array([0, 1, -1, 0]) / np.sqrt(2)
def pauli(theta):                         # measurement in x-z plane
    return np.cos(theta) * sz + np.sin(theta) * sx
def E2q(a, b):
    op = np.kron(pauli(a), pauli(b))
    return np.vdot(singlet, op @ singlet).real
best = 0.0
for _ in range(20000):
    a, ap, b, bp = rng.uniform(0, 2 * np.pi, 4)
    s = abs(E2q(a, b) + E2q(a, bp) + E2q(ap, b) - E2q(ap, bp))
    best = max(best, s)
print(f"2-qubit singlet max CHSH over 20k settings: {best:.4f}  (2 sqrt(2) = {2*np.sqrt(2):.4f})")
print(f"random-search max:  classical {S_classical.max():.3f}   "
      f"fraymus-fiber {S_fraymus.max():.3f}   quantum {S_quantum.max():.3f}")

# ---------- figure ----------
fig, ax = plt.subplots(2, 2, figsize=(13, 9))

ax[0, 0].plot(dgrid, E_samp, 'o', color='cyan', ms=5,
              label='Fraymus w-fiber (sampled)')
ax[0, 0].plot(dgrid, E_lin(dgrid), '--', color='cyan', lw=1,
              label='classical linear  -(1-2d/pi)')
ax[0, 0].plot(dgrid, -np.cos(dgrid), 'r-', lw=2,
              label='quantum singlet  -cos(d)')
ax[0, 0].set(xlabel='angle difference d', ylabel='E(d)',
             title='correlators: the fiber gives the LINEAR one')
ax[0, 0].legend(fontsize=8); ax[0, 0].grid(alpha=0.3)

ax[0, 1].plot(th, S_lin, color='cyan', lw=2, label='classical/Fraymus  S(t)')
ax[0, 1].plot(th, S_cos, 'r-', lw=2, label='quantum  S(t) = |3cos t + cos 3t|')
ax[0, 1].axhline(2, color='gray', ls='--', lw=1, label='classical bound 2')
ax[0, 1].axhline(2 * np.sqrt(2), color='r', ls=':', lw=1.5,
                 label='Tsirelson 2*sqrt(2) = 2.828')
ax[0, 1].axvline(np.pi / 4, color='k', ls=':', lw=0.8)
ax[0, 1].annotate('pi/4: maximal incompatibility', (np.pi / 4, 3.4),
                  fontsize=8, rotation=90, va='bottom')
ax[0, 1].set(xlabel='equal spacing theta', ylabel='S',
             title='the symmetric family — quantum peaks exactly at pi/4')
ax[0, 1].legend(fontsize=8); ax[0, 1].grid(alpha=0.3)

bins = np.linspace(0, 4, 81)
ax[1, 0].hist(S_quantum, bins=bins, histtype='step', color='r', lw=2,
              label='quantum (40k settings)')
ax[1, 0].hist(S_classical, bins=bins, histtype='step', color='cyan', lw=2,
              label='classical = Fraymus fiber')
ax[1, 0].axvline(2, color='gray', ls='--'); ax[1, 0].axvline(2 * np.sqrt(2), color='r', ls=':')
ax[1, 0].set(xlabel='S', ylabel='count',
             title='no quantum setting exceeds 2.828; none classical exceeds 2')
ax[1, 0].legend(fontsize=8); ax[1, 0].grid(alpha=0.3)

ax[1, 1].axis('off')
ax[1, 1].text(0.02, 0.95, "WHY 2*sqrt(2)?", fontsize=12, weight='bold',
              transform=ax[1, 1].transAxes)
ax[1, 1].text(0.02, 0.85,
    "Correlators are unit-vector inner products.\n"
    "Optimal settings sit 45 deg apart -> each term = cos(pi/4).\n"
    "S_max = 4 * sqrt(2)/2 = 2*sqrt(2): the square's DIAGONAL.\n\n"
    "Operator view: B^2 = 4I + [A1,A2][B1,B2], ||B^2|| <= 8.\n"
    "Saturated only when commutators are MAXIMAL (Pauli algebra):\n"
    "2*sqrt(2) = maximal incompatibility.\n\n"
    "Fraymus verdict: the w-fiber is a 1-D hidden variable ->\n"
    "linear correlator -> bounded at 2 forever (Bell).\n"
    "Reaching 2*sqrt(2) needs the fiber to carry AMPLITUDE\n"
    "(complex structure), same wall as the entropy audit:\n"
    "1-D fiber = classical.  Quantum lives one dimension up.",
    fontsize=9, family='monospace', transform=ax[1, 1].transAxes, va='top')

fig.suptitle("v16: the Tsirelson bound — why everything settles to 2*sqrt(2)", fontsize=13)
plt.tight_layout()
plt.savefig('outputs/fraymus_v16_tsirelson.png', dpi=120)
print("saved fraymus_v16_tsirelson.png")
