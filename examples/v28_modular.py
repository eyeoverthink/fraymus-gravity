"""v28: the complete modular data — the golden category IS (G2)_1.

The Fibonacci anyon category is fully specified by its modular data:

  S = (1/D) [[1, phi], [phi, -1]],   D^2 = 1 + phi^2 = phi + 2
  T = diag(1, e^{4 pi i / 5})         (theta_tau = pentagon spin)

Checks:
  1. S unitary, S^2 = C = I (self-dual charges)
  2. Verlinde: N^c_ab = sum_x S_ax S_bx S*_cx / S_1x
     -> reconstructs tau x tau = 1 + tau FROM S alone
  3. Gauss-Milgram: (1/D) sum_a d_a^2 theta_a = e^{2 pi i c/8}
     -> extracts chiral central charge c = 14/5 (mod 8)
  4. (ST)^3 = Theta * C : the modular relation holds

The identification: the category with this data is (G2)_1, the WZW
model of the EXCEPTIONAL group G2 at level 1 (also (F4)_1 data).
c = 14k/(k+4)|_{k=1} = 14/5.  The quantum dimension of G2's 7-dim
fundamental at level 1 IS phi: golden ratio lives in the root
system of the exceptional groups.

If the horizon is the edge of this topological phase, its chiral
edge CFT has c = 14/5 -> quantized thermal Hall conductance
kappa = c * (pi^2 k_B^2 / 3h) T.
"""
import numpy as np
import matplotlib.pyplot as plt
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
from fraymus.model import PHI

D2 = 1 + PHI**2              # = phi + 2
D = np.sqrt(D2)
d = np.array([1.0, PHI])     # quantum dims (1, tau)

# ---- S matrix -----------------------------------------------------------
S = np.array([[1, PHI], [PHI, -1]]) / D
print("S =\n", np.round(S, 6))
print("S^2 =\n", np.round(S @ S, 6), "  (should be I)")

# ---- Verlinde reconstruction --------------------------------------------
def verlinde(a, b, c):
    return sum(S[a, x] * S[b, x] * np.conj(S[c, x]) / S[0, x] for x in range(2)).real

N = np.zeros((2, 2, 2))
for a in range(2):
    for b in range(2):
        for c in range(2):
            N[a, b, c] = round(verlinde(a, b, c))
print("\nVerlinde reconstruction of fusion rules:")
for (a, b, c), v in np.ndenumerate(N):
    if v: print(f"  N^{c}_{'1t'[a]}{'1t'[b]} = {int(v)}")
print("  -> tau x tau = 1 + tau  recovered from S alone:",
      N[1, 1, 0] == 1 and N[1, 1, 1] == 1)

# ---- topological spins / T ----------------------------------------------
theta = np.array([1.0, np.exp(4j * np.pi / 5)])
T = np.diag(theta)

# ---- Gauss-Milgram: chiral central charge --------------------------------
Theta = (d**2 @ theta) / D
c_mod8 = 8 * np.angle(Theta) / (2 * np.pi)
print(f"\nGauss sum  (1/D) sum d_a^2 theta_a = {Theta:.4f}")
print(f"|Theta| = {abs(Theta):.6f} (must be 1)")
print(f"arg = {np.degrees(np.angle(Theta)):.3f} deg = 7pi/10 = 126 deg")
print(f"chiral central charge c mod 8 = {c_mod8:.4f}   (expect 14/5 = 2.8)")

# ---- (ST)^3 modular relation --------------------------------------------
ST3 = np.linalg.matrix_power(S @ T, 3)
print("\n(ST)^3 =\n", np.round(ST3, 6))
print("scalar part =", np.round(ST3[0, 0], 6), " -> equals Theta?",
      np.isclose(ST3[0, 0], Theta))

# ---- the G2 identification ----------------------------------------------
c_G2 = 14 * 1 / (1 + 4)
print(f"\n(G2)_1 WZW central charge: 14k/(k+4)|k=1 = {c_G2}")
print("Fibonacci category == (G2)_1 == (F4)_1 modular data.")
print("The 7-dim fundamental of G2 has q-dimension phi at level 1.")

# ======== figure =========================================================
fig, ax = plt.subplots(1, 4, figsize=(18, 5))

im = ax[0].imshow(S, cmap='RdBu', vmin=-1, vmax=1)
for i in range(2):
    for j in range(2):
        ax[0].text(j, i, f"{S[i,j]:.3f}", ha='center', va='center', fontsize=13)
ax[0].set(xticks=[0, 1], yticks=[0, 1], xticklabels=['1', 'tau'],
          yticklabels=['1', 'tau'], title='A) modular S = (1/D)[[1,phi],[phi,-1]]')
plt.colorbar(im, ax=ax[0], fraction=0.046)

# Verlinde bars
labels = ['1x1', '1xt', 'txt->1', 'txt->t']
true = [1, 1, 1, 1]
recon = [N[0,0,0], N[0,1,1], N[1,1,0], N[1,1,1]]
x = np.arange(4)
ax[1].bar(x - .2, true, .4, label='known fusion', color='gold')
ax[1].bar(x + .2, recon, .4, label='Verlinde from S', color='navy')
ax[1].set(xticks=x, xticklabels=labels, yticks=[0, 1],
          title='B) Verlinde: S alone regenerates tau x tau = 1 + tau')
ax[1].legend(fontsize=8)

# Gauss sum vector diagram
ax[2].quiver(0, 0, 1, 0, angles='xy', scale_units='xy', scale=1,
             color='gray', width=0.012, label='d_1^2 theta_1 = 1')
t = np.exp(4j * np.pi / 5)
ax[2].quiver(1, 0, PHI**2 * t.real, PHI**2 * t.imag, angles='xy',
             scale_units='xy', scale=1, color='gold', width=0.012,
             label='d_t^2 theta_t = phi^2 e^{4pi i/5}')
ax[2].quiver(0, 0, Theta.real * D, Theta.imag * D, angles='xy',
             scale_units='xy', scale=1, color='r', width=0.008,
             label=f'sum = D e^{{i*126 deg}}')
ax[2].set(xlim=(-2.5, 2.5), ylim=(-2.5, 2.5), aspect='equal',
          title='C) Gauss-Milgram sum -> c = 14/5 mod 8')
ax[2].axhline(0, color='k', lw=.5); ax[2].axvline(0, color='k', lw=.5)
ax[2].legend(fontsize=7, loc='lower left'); ax[2].grid(alpha=0.3)

ax[3].axis('off')
ax[3].text(0, 1,
    "THE CATEGORY IS IDENTIFIED\n\n"
    "S^2 = I,  (ST)^3 = Theta I\n"
    "Theta = e^{i 7pi/10}  ->  c = 14/5 mod 8\n\n"
    "This modular data IS (G2)_1\n"
    "(equivalently (F4)_1):\n"
    "the WZW of the EXCEPTIONAL group.\n\n"
    "phi = q-dim of G2's 7-dim fundamental.\n"
    "The golden ratio lives inside\n"
    "exceptional Lie theory — not an\n"
    "arbitrary parameter.\n\n"
    "Horizon as topological edge:\n"
    "chiral CFT c = 14/5  ->\n"
    "thermal Hall kappa = (14/5) kappa_0 T",
    fontsize=10, family='monospace', va='top', transform=ax[3].transAxes)

fig.suptitle('v28: complete modular data — the golden category is (G2)_1,  c = 14/5', fontsize=13)
plt.tight_layout()
plt.savefig('outputs/fraymus_v28_modular.png', dpi=120)
print("\nsaved fraymus_v28_modular.png")
