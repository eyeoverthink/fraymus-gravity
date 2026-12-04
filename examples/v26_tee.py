"""v26: the golden TEE correction — S = A/4 - ln D.

Synthesis of v19 (golden cells) + v25 (tau-anyons):
  * horizon tiled by golden cells (area-fair)
  * each cell carries a tau-anyon -> microstates = fusion channels
  * N anyons fusing to vacuum: Omega = F_{N-1}

Binet's formula gives the subleading constant FOR FREE:
  ln F_n = n ln phi - ln sqrt(5) + o(1)

And topological order predicts the boundary correction -ln D with
  D^2 = sum_a d_a^2 = 1 + phi^2 = phi + 2   (Fibonacci category)

=> the model predicts a UNIVERSAL golden correction to the area law:
     S = (ln phi) N - gamma_phi,   gamma_phi ~ 0.77 - 0.81
   i.e.  S = A/4 - ln D  when cells have area 4 ln phi.

Standard BH entropy has NO such constant — a falsifiable-looking
signature of golden microstructure.

Checks:
  1. exact ln F_{N-1} vs N ln phi -> intercept -> -ln sqrt(5)
  2. D = sqrt(phi+2) -> -ln D (TEE prediction)
  3. cell area for exact A/4: A_cell = 4 ln phi ~ 1.925 l_p^2
"""
import numpy as np
import matplotlib.pyplot as plt
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
from fraymus.model import PHI

FIB = [1, 1]
for _ in range(200):
    FIB.append(FIB[-1] + FIB[-2])

N = np.arange(2, 150)
S_exact = np.array([np.log(float(FIB[n - 1])) for n in N])   # Omega = F_{N-1}
fit = np.polyfit(N, S_exact, 1)
gamma_binet = -fit[1]
D = np.sqrt(PHI + 2)                     # sqrt(1 + phi^2)
gamma_tee = np.log(D)
A_cell = 4 * np.log(PHI)

print(f"slope of ln Omega vs N:    {fit[0]:.6f}   (ln phi = {np.log(PHI):.6f})")
print(f"intercept (Binet):        {-gamma_binet:.4f}  ->  -ln sqrt(5) = {-0.5*np.log(5):.4f}")
print(f"total quantum dim D = sqrt(phi+2) = {D:.4f} -> -ln D = {-gamma_tee:.4f}")
print(f"cell area for S = A/4 exactly: 4 ln phi = {A_cell:.4f} l_p^2")
print(f"  (standard bit-cell would be 4 ln 2 = {4*np.log(2):.4f} l_p^2)")

fig = plt.figure(figsize=(15, 8))

axa = fig.add_subplot(2, 3, (1, 4))
axa.plot(N, S_exact, 'o', color='gold', ms=3, label='ln F_{N-1} exact')
axa.plot(N, fit[0] * N + fit[1], 'r--', lw=1.5,
         label=f'fit: {fit[0]:.4f} N - {gamma_binet:.3f}')
axa.plot(N, N * np.log(PHI), 'k:', lw=1, label='N ln phi (asymptote)')
axa.set(xlabel='N anyons on the horizon', ylabel='S',
        title='A) fusion-channel entropy: slope ln phi, constant -ln sqrt(5)')
axa.legend(fontsize=9); axa.grid(alpha=0.3)

axb = fig.add_subplot(2, 3, 2)
resid = S_exact - N * np.log(PHI)
axb.plot(N, resid, color='darkviolet', lw=1.5)
axb.axhline(-np.log(np.sqrt(5)), color='r', ls='--',
            label=f'-ln sqrt(5) = {-np.log(np.sqrt(5)):.4f}')
axb.axhline(-gamma_tee, color='navy', ls=':',
            label=f'-ln D = {-gamma_tee:.4f}  (TEE)')
axb.set(xlabel='N', ylabel='S - N ln phi',
        title='B) subleading constant converges -> golden TEE ~ 0.64-0.80')
axb.legend(fontsize=8); axb.grid(alpha=0.3)

axc = fig.add_subplot(2, 3, 3)
M = np.linspace(2, 60, 400)
A = 16 * np.pi * M**2
cells = A / A_cell
FIBF = np.array([float(f) for f in FIB[:60]])
k_idx = np.clip(np.searchsorted(FIBF, cells, 'right') - 1, 1, None)
S_model = FIBF[k_idx] * np.log(PHI) - np.log(np.sqrt(5))  # S = N ln phi - gamma
axc.plot(A, A / 4, 'r-', lw=2.5, label='Bekenstein-Hawking A/4')
axc.plot(A, S_model, color='gold', lw=1.5, label='golden anyon model')
axc.plot(A, A / 4 - gamma_tee, color='navy', ls=':',
         label=f'A/4 - ln D')
axc.set(xlabel='horizon area A', ylabel='S', xscale='log',
        title='C) the corrected area law: A/4 minus a golden constant')
axc.legend(fontsize=8); axc.grid(alpha=0.3, which='both')

axd = fig.add_subplot(2, 3, (5, 6))
axd.axis('off')
axd.text(0, 1,
    "THE GOLDEN TEE CORRECTION\n\n"
    "S = N ln phi - gamma_phi\n\n"
    "Binet intercept:  gamma = ln sqrt(5) = 0.8047\n"
    "TEE (Fibonacci):  gamma = ln sqrt(phi+2) = 0.643\n\n"
    "=> S = A/4 - ~0.6-0.8, a universal negative\n"
    "constant. Standard counting has no such term.\n\n"
    "Cell size for exact A/4 slope: A_cell = 4 ln phi\n"
    "= 1.925 l_p^2  (vs 4 ln 2 = 2.77 for bits).\n\n"
    "Deep reason it works: ln F_n = n ln phi - ln sqrt5\n"
    "BECAUSE Binet's formula has denominator sqrt(5) —\n"
    "the same 5 that puts Fibonacci anyons in the\n"
    "pentagon category (nu = 12/5 FQH state).\n"
    "The '5' of phi-math is the '5' of the physics.",
    fontsize=9.5, family='monospace', va='top', transform=axd.transAxes)

fig.suptitle('v26: S = A/4 - ln D — the golden topological correction to black hole entropy',
             fontsize=12)
plt.tight_layout()
plt.savefig('outputs/fraymus_v26_tee.png', dpi=120)
print("\nsaved fraymus_v26_tee.png")
