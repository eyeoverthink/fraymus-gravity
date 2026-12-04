"""v27: golden thermodynamics — the mass ladder and quantized evaporation.

Consequences of v19 + v25 + v26 (Fibonacci cell count, tau-anyon per cell,
S = ln F_{N-1}):

  * N = F_k cells => mass spectrum is a GOLDEN LADDER:
        M_k^2 = N * A_cell / (16 pi) = F_k * ln phi / (4 pi)
    the hole can only sit at Fibonacci masses.

  * Evaporation descends the ladder.  Transition k -> k-1 radiates
        dM_k = M_k - M_{k-1}  ->  M_k (1 - 1/sqrt(phi)) = 0.214 M_k
    ~21% of remaining mass per burst.  Successive burst energies in
    ratio 1/sqrt(phi).

  * Entropy drop per transition: dS_k = (F_k - F_{k-1}) ln phi
                                    = F_{k-2} ln phi
    => effective temperature T_k = dM_k / dS_k.
    Check: does T_k ~ 1/M_k (Hawking) fall out?

  * Log-correction audit: ln F_n = n ln phi - ln sqrt5
        + ln(1 - (-1)^n phi^{-2n})
    residual ~ +-phi^{-2n}: EXPONENTIAL, alternating sign, no ln term.
    => golden counting predicts coefficient of ln A = 0
       (LQG/Cardy counting gives -3/2).  Falsifiable difference.
"""
import numpy as np
import matplotlib.pyplot as plt
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
from fraymus.model import PHI

FIB = [1, 1]
for _ in range(120):
    FIB.append(FIB[-1] + FIB[-2])
F = np.array(FIB, float)

LNP = np.log(PHI)
A_CELL = 4 * LNP                       # from v26

# ---- golden mass ladder -----------------------------------------------
k = np.arange(5, 45)                   # skip tiny holes
M = np.sqrt(F[k] * LNP / (4 * np.pi))  # M_k^2 = F_k ln phi / 4pi
ratio_M = M[1:] / M[:-1]
print(f"M_(k+1)/M_k -> {ratio_M[-1]:.6f}   (sqrt(phi) = {np.sqrt(PHI):.6f})")

# ---- burst spectrum ----------------------------------------------------
dM = M[1:] - M[:-1]
frac = dM / M[1:]
print(f"dM/M per burst -> {frac[-1]:.6f}   (1 - 1/sqrt(phi) = {1 - 1/np.sqrt(PHI):.6f})")
burstrat = dM[:-1] / dM[1:]
print(f"successive burst ratio -> {burstrat[-1]:.6f}   (1/sqrt(phi) = {1/np.sqrt(PHI):.6f})")

# ---- effective temperature ---------------------------------------------
# dS_k = (F_k - F_{k-1}) ln phi = F_{k-2} ln phi
dS = F[k[1:] - 2] * LNP
T = dM / dS
TM = T * M[1:]
hawking = 1 / (8 * np.pi)
print(f"\nT_k*M_k -> {TM[-1]:.5f}   vs Hawking 1/(8pi) = {hawking:.5f}   "
      f"ratio {TM[-1]/hawking:.3f}")
print(f"predicted prefactor phi^2 (1-phi^-1/2)/(4pi) = "
      f"{PHI**2*(1-1/np.sqrt(PHI))/(4*np.pi):.5f}")

# ---- log-correction audit ----------------------------------------------
n = np.arange(3, 90)
lnF = np.array([np.log(float(FIB[i])) for i in n - 1])   # FIB[i] = F_{i+1} -> ln F_n
res = lnF - (n * LNP - np.log(np.sqrt(5)))               # ln F_n = n ln phi - ln sqrt5 + r_n
print(f"\nresidual ln F_n - [n ln phi - ln sqrt5]:")
print(f"  at N=10: {res[7]:.2e}   N=40: {res[37]:.2e}   N=80: {res[77]:.2e}")
nz = np.abs(res) > 1e-17
print(f"  theory: res_n = ln(1 - (-1)^n phi^{{-2n}}) -> |res| = phi^{{-2n}}"
      f" = exp({-2*LNP:.4f} N) -> exponential, NO ln-term")
print(f"  sign(res) alternates (Lucas parity): {np.sign(res[7:13]).astype(int)}")

# ======== figure ========================================================
fig = plt.figure(figsize=(16, 11))
gs = fig.add_gridspec(3, 3, height_ratios=[3, 2.6, 2.6], hspace=0.42, wspace=0.3)

axa = fig.add_subplot(gs[0, :])
for i, ki in enumerate(k):
    axa.plot([ki, ki + 1], [M[i], M[i]], color='gold', lw=4, solid_capstyle='butt')
axa.set(xlabel='ladder index k (N = F_k cells)', ylabel='M_k', yscale='log',
        title='A) the golden mass ladder: black holes only at Fibonacci masses')
axa.grid(alpha=0.3, which='both')
axa2 = axa.twinx()
axa2.semilogy(k[:-1] + 0.5, ratio_M, 'o', color='darkviolet', ms=4)
axa2.axhline(np.sqrt(PHI), color='r', ls='--')
axa2.set_ylabel('M_(k+1)/M_k', color='darkviolet')
axa2.annotate(f'ratio -> sqrt(phi) = {np.sqrt(PHI):.3f}', xy=(k[-12], np.sqrt(PHI)),
              xytext=(k[-25], np.sqrt(PHI) * 1.6), color='r',
              arrowprops=dict(arrowstyle='->', color='r'))

axb = fig.add_subplot(gs[1, 0])
axb.plot(M[1:], frac, 'o-', color='darkorange')
axb.axhline(1 - 1 / np.sqrt(PHI), color='r', ls='--',
            label=f'1 - 1/sqrt(phi) = {1-1/np.sqrt(PHI):.4f}')
axb.set(xscale='log', xlabel='M', ylabel='dM / M',
        title='B) each evaporation burst sheds ~21.4% of the remaining mass')
axb.legend(); axb.grid(alpha=0.3, which='both')

axc = fig.add_subplot(gs[1, 1])
axc.plot(M[1:], TM, 'o-', color='teal', label='T_k * M_k (ladder)')
axc.axhline(hawking, color='r', ls='--', label=f'Hawking 1/(8pi) = {hawking:.4f}')
axc.axhline(TM[-1], color='teal', ls=':',
            label=f'golden limit {TM[-1]:.4f} = phi^2(1-phi^-1/2)/(4pi)')
axc.set(xscale='log', xlabel='M', ylabel='T * M',
        title='C) burst temperature recovers T ~ 1/M, prefactor 1.12x Hawking')
axc.legend(fontsize=8); axc.grid(alpha=0.3, which='both')

axd = fig.add_subplot(gs[1, 2])
axd.semilogy(n[nz], np.abs(res[nz]), '.', color='navy')
axd.semilogy(n, np.exp(-2 * LNP * n), 'r--',
             label='theory: |res| = phi^{-2n}')
axd.set(xlabel='N cells', ylabel='|residual|',
        title='D) log-correction audit: residual decays exp(-2 ln phi * N)\n'
              'with alternating sign -> coefficient of ln A is ZERO')
axd.legend(); axd.grid(alpha=0.3)

axt = fig.add_subplot(gs[2, :])
axt.axis('off')
axt.text(0, 1,
    "GOLDEN THERMODYNAMICS\n\n"
    "Mass ladder:  M_k = sqrt(F_k ln phi / 4pi)  ->  M_(k+1)/M_k -> sqrt(phi)\n"
    "Bursts: each transition radiates dM = 0.214 M (fraction 1 - 1/sqrt(phi));\n"
    "        successive burst energies step by 1/sqrt(phi).\n"
    "Temperature:  T_k = dM/dS -> T*M -> phi^2(1-phi^-1/2)/(4pi) = 0.045\n"
    "        = 1.12 x the Hawking product.  T ~ 1/M EMERGES from combinatorics.\n"
    "Log correction: ln F_{N-1} has NO ln N term (residual exp-small,\n"
    "        alternating sign) -> golden counting predicts ln-A coefficient 0\n"
    "        vs the -3/2 of LQG/Cardy counting.  Falsifiable difference.\n\n"
    "Evaporation is NOT continuous: it is a burst cascade in golden ratio,\n"
    "ending in ~21%-of-mass quanta — the discrete Hawking spectrum.",
    fontsize=9.5, family='monospace', va='top', transform=axt.transAxes)

fig.suptitle('v27: golden thermodynamics — mass ladder, burst evaporation, emergent T ~ 1/M',
             fontsize=12)
plt.subplots_adjust(top=0.93)
plt.savefig('outputs/fraymus_v27_thermo.png', dpi=120)
print("\nsaved fraymus_v27_thermo.png")
