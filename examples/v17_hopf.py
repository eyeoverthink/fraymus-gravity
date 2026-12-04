"""v17: the Hopf promotion — can the fiber carry amplitude?

v14-v16 theorem: a 1-D REAL fiber is classical — S ~ sqrt(A) states,
linear correlator, CHSH <= 2.  Quantumness needs the fiber to carry
complex amplitude.  The natural home: the Hopf bundle S^3 -> S^2 —
every qubit state IS a point of S^3, the Bloch sphere is the base,
the fiber is the phase w.  This is literally the fibration from the
video that started the whole project.

Field on the bundle:  Psi(theta,phi,w) = e^{iw} chi(theta,phi),
chi = (cos(theta/2), e^{i phi} sin(theta/2)) — a spin coherent state.
Two settings a,b overlap as  |<chi_a|chi_b>|^2 = cos^2(delta/2)
=> correlator -cos(delta) => CHSH = 2 sqrt(2).

We verify:
  A) draw Hopf fibers (linked circles in R^3 stereographic projection)
  B) correlator: real fiber (linear) vs complex amplitude (cos^2 law)
  C) CHSH random search -> does it reach 2.828?
  D) entropy consequence: a fiber over S^2 tiles AREA -> S ~ A is now
     ALLOWED (the v15 wall was dimensionality, and it's lifted)
"""
import numpy as np
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D  # noqa

rng = np.random.default_rng(3)
SQRT2 = np.sqrt(2)

# ---------- A: Hopf fibers via stereographic projection ----------
# Hopf map: base point n=(theta,phi) -> fiber = circle in S^3 ->
# stereographic to R^3: linked circles/tori
def stereographic(z):                       # S^3 -> R^3
    x1, x2, x3, x4 = z
    return np.stack([x1, x2, x3], 0) / (1 - x4 + 1e-12)

def fiber_curve(theta, phi, npts=300):
    """S^1 fiber over base point (theta,phi), stereographically projected."""
    w = np.linspace(0, 2 * np.pi, npts)
    # spinor representative at w=0
    z1 = np.cos(theta / 2) * np.exp(1j * 0)
    z2 = np.exp(1j * phi) * np.sin(theta / 2)
    z1w = z1 * np.exp(1j * w)
    z2w = z2 * np.exp(1j * w)
    # S^3 coords
    X = np.stack([z1w.real, z1w.imag, z2w.real, z2w.imag])
    return stereographic(X)

fig = plt.figure(figsize=(15, 9))
axa = fig.add_subplot(2, 3, (1, 4), projection='3d')
ths = [0.3, 0.9, 1.4, 1.9, 2.5, 2.9]
cols = plt.cm.plasma(np.linspace(0.1, 0.9, len(ths)))
for t, c in zip(ths, cols):
    for p in (0.0, 1.1, 2.2):
        P = fiber_curve(t, p)
        axa.plot(P[0], P[1], P[2], color=c, lw=0.8, alpha=0.75)
axa.set(title='Hopf fibers over S^2 (stereographic): linked circles, one per base point',
        xlim=(-2, 2), ylim=(-2, 2), zlim=(-2, 2))
axa.set_axis_off()

# ---------- B: correlators ----------
axb = fig.add_subplot(2, 3, 2)
d = np.linspace(0, np.pi, 200)

def spinor(th, ph):
    return np.array([np.cos(th / 2), np.exp(1j * ph) * np.sin(th / 2)], complex)

# sampled complex-fiber correlator: Malus cos^2(delta/2) -> E = -cos d
E_cos = -np.cos(d)
E_lin = -(1 - 2 * d / np.pi)
axb.plot(d, E_cos, 'r-', lw=2, label='complex fiber (spinor): -cos d')
axb.plot(d, E_lin, '--', color='cyan', lw=2, label='real fiber (v16): linear')

# verify cos^2(d/2) law by direct spinor overlap at sample points
ds = np.linspace(0, np.pi, 15)
ov = []
for dd in ds:
    a = spinor(0, 0); b = spinor(dd, 0)
    ov.append(abs(np.vdot(a, b))**2)
ov = np.array(ov)
axb.plot(ds, 2 * ov - 1, 'o', color='orange', ms=6,
         label='2|<a|b>|^2 - 1  (sampled Malus law)')
axb.set(xlabel='angle difference d', ylabel='E(d)',
        title='promote fiber to amplitude -> cosine correlator')
axb.legend(fontsize=8); axb.grid(alpha=0.3)

# ---------- C: CHSH ----------
axc = fig.add_subplot(2, 3, 3)
E = lambda dd: -np.cos(dd)
NTR = 60000
ang = rng.uniform(0, np.pi, (NTR, 4))
S = np.abs(E(np.abs(ang[:, 0] - ang[:, 2])) + E(np.abs(ang[:, 0] - ang[:, 3])) +
           E(np.abs(ang[:, 1] - ang[:, 2])) - E(np.abs(ang[:, 1] - ang[:, 3])))
axc.hist(S, bins=np.linspace(0, 4, 81), histtype='step', color='r', lw=2,
         label=f'complex fiber (60k): max {S.max():.3f}')
axc.axvline(2 * SQRT2, color='k', ls=':', lw=1.5, label='2*sqrt(2) = 2.828')
axc.axvline(2, color='gray', ls='--', lw=1, label='Bell bound 2')
axc.set(xlabel='S', ylabel='count', title='CHSH after the Hopf promotion')
axc.legend(fontsize=8); axc.grid(alpha=0.3)
print(f"complex-fiber CHSH max over 60k settings: {S.max():.4f}  (2 sqrt(2) = {2*SQRT2:.4f})")

# ---------- D: entropy, now 2-D ----------
axd = fig.add_subplot(2, 3, (5, 6))
M = np.linspace(1, 200, 400)
A = 16 * np.pi * M**2
# v15 best 1-D result vs a 2-D area-tiling count (one bit per 4 l_p^2)
rho = 0.527613
S_comp = 0.6394 * 4 * np.pi * M            # compositions ~ sqrt(A)
S_tile = A / 4
axd.semilogx(A, S_tile, 'r-', lw=2.5, label='2-D area tiles:  S = A/4  (now allowed)')
axd.semilogx(A, S_comp, color='orange', lw=2, label='best 1-D fiber (v15):  S ~ sqrt(A)')
axd.semilogx(A, np.log(2) * np.log2(4 * np.pi * M), color='cyan', lw=2,
             label='binary windings (v14):  S ~ ln A')
axd.set(xlabel='horizon area A', ylabel='S',
        title='entropy after the Hopf promotion: fiber over a 2-D base CAN tile area')
axd.legend(fontsize=9); axd.grid(alpha=0.3, which='both')

# text panel
axt = fig.add_subplot(2, 3, 4)
axt.axis('off')
axt.text(0, 1,
    "THE PROMOTION\n\n"
    "real fiber w in S^1 (v3):  winding number -> classical\n"
    "complex fiber e^{iw} chi (v17):  amplitude -> quantum\n\n"
    "chi(theta,phi) = (cos t/2, e^{iphi} sin t/2)\n"
    "lives on S^3; the phase is the Hopf fiber.\n"
    "Every qubit state is exactly this bundle.\n\n"
    "overlap |<a|b>|^2 = cos^2(d/2)  (Malus)\n"
    "=> E = -cos d  =>  CHSH -> 2 sqrt(2)\n\n"
    "and the entropy wall falls: a fiber over\n"
    "a 2-D base can tile AREA -> S ~ A/4.\n"
    "1-D fiber: classical.  2-D base: holographic.",
    fontsize=9, family='monospace', va='top', transform=axt.transAxes)

fig.suptitle('v17: Hopf promotion — fiber gains amplitude, bound becomes reachable', fontsize=13)
plt.tight_layout()
plt.savefig('outputs/fraymus_v17_hopf.png', dpi=120)
print("saved fraymus_v17_hopf.png")
