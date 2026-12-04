"""v14: entropy of the golden horizon — testing Fibonacci microstates.

Bekenstein-Hawking: S_BH = A/4 (Planck units).  If the hole's states are
the v3/v13 winding modes — integer Fibonacci numbers on the compact
fiber — we can COUNT them and ask: does the golden tower reproduce an
area law, or does it predict something else?

Setup: horizon areal radius R = 2M (isotropic r_h = M/2 -> R = 2M).
Modes are windings on the horizon circle, circumference C = 2 pi R,
with a UV cutoff lambda_P = 1: allowed iff C / F_n >= lambda_P,
i.e. F_n <= C.  Distinct Fibonacci numbers -> n_max ~ log_phi(C).

Two occupation rules:
  binary:  each mode present/absent            -> S = n_max ln 2
  golden:  each mode has g_n = phi^n states    -> S = ln phi * n(n+1)/2

Compare against S_BH = A/4 = 4 pi M^2 and a dense (all-integer) spectrum.

Then the entropy budget during Hawking evaporation: does
S_hole + S_rad stay non-decreasing (generalized second law)?
"""
import numpy as np
import matplotlib.pyplot as plt
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
from fraymus.model import PHI

# Fibonacci numbers up to a big bound
FIBS = [1, 1]
while FIBS[-1] < 1e9:
    FIBS.append(FIBS[-1] + FIBS[-2])
FIBS = np.array(FIBS[1:], float)          # 1,2,3,5,8,...


def n_max(M):
    """# of Fibonacci windings fitting on the horizon circle."""
    C = 4 * np.pi * M                      # circumference, areal R = 2M
    return int(np.searchsorted(FIBS, C, 'right'))


def S_fib(M):   return np.log(2) * n_max(M)
def S_gold(M):
    n = n_max(M)
    return np.log(PHI) * n * (n + 1) / 2
def S_dense(M):  return np.log(2) * 4 * np.pi * M       # all integers m <= C
def S_BH(M):     return 4 * np.pi * M**2                 # A/4, A = 16 pi M^2


M = np.linspace(1.0, 30.0, 400)
A = 16 * np.pi * M**2

Sf = np.array([S_fib(m) for m in M])
Sg = np.array([S_gold(m) for m in M])
Sd = np.array([S_dense(m) for m in M])
Sb = S_BH(M)

fig = plt.figure(figsize=(14, 8))

# --- A: schematic — winding modes on the horizon circle ---
axa = fig.add_subplot(2, 2, 1)
th = np.linspace(0, 2 * np.pi, 600)
axa.plot(np.cos(th), np.sin(th), 'w-', lw=2)
Mm = 3.0
nm = n_max(Mm)
cols = plt.cm.plasma(np.linspace(0.15, 0.95, nm))
for j in range(nm):
    Fn = int(FIBS[j])
    r = 1 + 0.06 * np.sin(Fn * th)
    axa.plot(r * np.cos(th), r * np.sin(th), color=cols[j], lw=1,
             alpha=0.8)
axa.set(xlim=(-1.5, 1.5), ylim=(-1.5, 1.5), aspect='equal',
        title=f'horizon circle, M={Mm}: {nm} Fibonacci modes\n'
              f'(F_n = {", ".join(str(int(f)) for f in FIBS[:nm])})')
axa.axis('off')
axa.set_facecolor('black')

# --- B: S vs A ---
axb = fig.add_subplot(2, 2, 2)
axb.semilogy(A, Sb, 'r-', lw=2, label='Bekenstein-Hawking  A/4')
axb.semilogy(A, Sd, color='gray', ls='--', lw=1.5,
             label='dense spectrum (all m):  S ~ A^0.5')
axb.semilogy(A, Sg, color='gold', lw=1.5,
             label='Fibonacci, g_n = phi^n:  S ~ (ln A)^2')
axb.semilogy(A, Sf, color='cyan', lw=2,
             label='Fibonacci, binary:  S ~ ln A')
axb.set(xlabel='horizon area A', ylabel='entropy S',
        title='microstate counting vs area law')
axb.legend(fontsize=8); axb.grid(alpha=0.3)

# --- C: ratio S_counted / S_BH — the shortfall ---
axc = fig.add_subplot(2, 2, 3)
axc.semilogx(A, Sf / Sb, color='cyan', lw=2, label='Fibonacci binary / BH')
axc.semilogx(A, Sg / Sb, color='gold', lw=1.5, label='Fibonacci golden / BH')
axc.semilogx(A, Sd / Sb, color='gray', ls='--', label='dense / BH')
axc.axhline(1, color='r', ls=':', lw=1)
axc.set(xlabel='A', ylabel='S_counted / S_BH',
        title='shortfall: golden tower undercounts exponentially')
axc.legend(fontsize=8); axc.grid(alpha=0.3)

# --- D: entropy budget during evaporation (v13 parameters) ---
axd = fig.add_subplot(2, 2, 4)
M0, KAP = 4.0, 0.5
t = np.linspace(0, 0.999, 2000)
Mt = M0 * (1 - t)**(1 / 3)                 # M^3 linear decay (exact)
SBH = 4 * np.pi * Mt**2
# Hawking T = 1/(8 pi M); radiation carries dS_rad = (4/3) dE / T
dM = -np.gradient(Mt, t)
Srad = np.cumsum((4 / 3) * dM * 8 * np.pi * Mt)
Sfib_t = np.array([S_fib(m) for m in Mt])
axd.plot(t, SBH, 'r-', lw=2, label='S_BH (hole)')
axd.plot(t, Srad, color='orange', lw=2, label='S_rad (emitted)')
axd.plot(t, SBH + Srad, 'w--', lw=1.5, label='S_BH + S_rad  (GSL ~ok)')
axd.plot(t, Sfib_t, color='cyan', lw=1.5,
         label='Fibonacci micro S ~ ln M')
axd.plot(t, Sfib_t + Srad, color='cyan', ls=':', lw=2,
         label='S_fib + S_rad  (information? missing states)')
axd.set(xlabel='t / t_evap', ylabel='S',
        title='evaporation entropy budget')
axd.legend(fontsize=8); axd.grid(alpha=0.3)

fig.suptitle('v14: does the golden tower count enough states?', fontsize=13)
plt.tight_layout()
plt.savefig('outputs/fraymus_v14_entropy.png', dpi=120)
print(f"at M=10:  n_max={n_max(10)}  S_fib={S_fib(10):.1f}  "
      f"S_BH={S_BH(10):.0f}  ratio={S_fib(10)/S_BH(10):.4f}")
print(f"at M=30:  n_max={n_max(30)}  S_fib={S_fib(30):.1f}  "
      f"S_BH={S_BH(30):.0f}  ratio={S_fib(30)/S_BH(30):.5f}")
print("saved fraymus_v14_entropy.png")
