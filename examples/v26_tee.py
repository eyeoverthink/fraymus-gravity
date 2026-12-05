"""v26: the exact Fibonacci vacuum-sector count and its Binet intercept.

For N tau anyons, S = ln F_(N-1), which approaches N ln phi - 2 ln D.
The disk count fixes that algebraic intercept. Ground-state topological
entanglement entropy -ln D is a separate quantity.
"""
import numpy as np
import matplotlib.pyplot as plt
from fraymus.entropy import fibonacci, vacuum_entropy
from fraymus.model import PHI

N = np.arange(2, 150)
S_exact = np.array([vacuum_entropy(cells) for cells in N])
fit = np.polyfit(N[10:], S_exact[10:], 1)
D = np.sqrt(PHI + 2)
gamma_binet = 2 * np.log(D)
A_cell = 4 * np.log(PHI)

print(f"slope of ln Omega vs N:    {fit[0]:.6f}   (ln phi = {np.log(PHI):.6f})")
print(f"fitted intercept = {fit[1]:.6f}; -2 ln D = {-gamma_binet:.6f}")
print(f"S(N=2) = {S_exact[0]:.1f}; S(N=3) = {S_exact[1]:.1f}")
print(f"cell area for S = A/4 exactly: 4 ln phi = {A_cell:.4f} l_p^2")
print(f"  (standard bit-cell would be 4 ln 2 = {4*np.log(2):.4f} l_p^2)")

fig = plt.figure(figsize=(15, 8))

axa = fig.add_subplot(2, 3, (1, 4))
axa.plot(N, S_exact, 'o', color='gold', ms=3, label='ln F_{N-1} exact')
axa.plot(N, fit[0] * N + fit[1], 'r--', lw=1.5,
         label=f'fit: {fit[0]:.4f} N - {gamma_binet:.3f}')
axa.plot(N, N * np.log(PHI), 'k:', lw=1, label='N ln phi (asymptote)')
axa.set(xlabel='N anyons on the horizon', ylabel='S',
        title='A) fusion-channel entropy: slope ln phi, intercept −2 ln D')
axa.legend(fontsize=9); axa.grid(alpha=0.3)

axb = fig.add_subplot(2, 3, 2)
resid = S_exact - N * np.log(PHI)
axb.plot(N, resid, color='darkviolet', lw=1.5)
axb.axhline(-gamma_binet, color='r', ls='--', label=f'-2 ln D = {-gamma_binet:.4f}')
axb.set(xlabel='N', ylabel='S - N ln phi', title='B) Vacuum-sector intercept')
axb.legend(fontsize=8); axb.grid(alpha=0.3)

axc = fig.add_subplot(2, 3, 3)
M = np.linspace(2, 60, 400)
A = 16 * np.pi * M**2
cells = A / A_cell
ladder = np.array([fibonacci(rank) for rank in range(3, 27)])
k_idx = np.searchsorted(ladder, cells, 'right') - 1
S_model = np.array([vacuum_entropy(count) for count in ladder[k_idx]])
axc.plot(A, A / 4, 'r-', lw=2.5, label='Bekenstein-Hawking A/4')
axc.plot(A, S_model, color='gold', lw=1.5, label='golden anyon model')
axc.plot(A, A / 4 - gamma_binet, color='navy', ls=':', label='A/4 - 2 ln D')
axc.set(xlabel='horizon area A', ylabel='S', xscale='log',
        title='C) Exact counts on the calibrated ladder')
axc.legend(fontsize=8); axc.grid(alpha=0.3, which='both')

axd = fig.add_subplot(2, 3, (5, 6))
axd.axis('off')
axd.text(0, 1,
    "FIBONACCI VACUUM-CHANNEL COUNT\n\n"
    "S = ln F_(N-1) for N >= 2.\n"
    "Binet intercept: -ln(phi sqrt(5)) = -2 ln D.\n"
    "Finite-size residuals alternate and decay exponentially.\n\n"
    "One cell has area 4 ln phi by matching the A/4 slope.\n"
    "S is a log-dimension in the vacuum sector.\n"
    "Ground-state entanglement requires a state and partial trace.",
    fontsize=9.5, family='monospace', va='top', transform=axd.transAxes)

fig.suptitle('v26: exact Fibonacci vacuum counts and their asymptotic intercept',
             fontsize=12)
plt.tight_layout()
plt.savefig('outputs/fraymus_v26_tee.png', dpi=120)
print("\nsaved fraymus_v26_tee.png")
