"""v34: the Lucas sector — the horizon is a CLOSED edge.

v26 counted horizon microstates as an OPEN fusion chain:
Omega_open(N) = F_{N-1}  ->  S = N ln phi - ln sqrt5 (Binet).

But a black hole horizon is a CLOSED loop.  Periodic fusion chains
of tau-anyons are counted by trace powers of the fusion matrix:
    Omega_ring(N) = tr(N_tau^N) = phi^N + (-phi)^{-N} = L_N
(LUCAS numbers — v21 already found them as the ring-sector of the
golden-mean shift; the same matrix serves both).

Consequences:
  * ln L_N = N ln phi + ln(1 + (-1)^N phi^{-2N})
    -> S = A/4 with NO constant correction — only an ALTERNATING
       +-phi^{-2N} oscillation (the Lucas parity term — the same
       sign-flipping residual found in v27's audit).
  * The two sectors differ only subleading:
        open/vacuum chain : -2 ln D = -1.286  (TEE: -ln D per boundary;
        closed ring       : 0 + (-1)^N phi^{-2N}
        IDENTITY phi*sqrt5 = phi+2 = D^2 makes the Binet constant
        exactly -2 ln D)
  * A spherical horizon is neither — its count is the STRING-NET
    problem on the phyllotactic triangulation (open problem,
    attack of v35).

Also noted: the parity oscillation means the two sectors converge
to each other exponentially — the model's entropy is robust to
boundary topology at O(phi^{-2N}).
"""
import numpy as np
import matplotlib.pyplot as plt
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
from fraymus.model import PHI

LNP = np.log(PHI)

# exact counts
FIB = [0, 1, 1]                      # F_0=0, F_1=1, F_2=1
LUC = [2, 1]                         # L_0=2, L_1=1
for _ in range(120):
    FIB.append(FIB[-1] + FIB[-2])
    LUC.append(LUC[-1] + LUC[-2])

N = np.arange(2, 60)
S_open = np.array([np.log(float(FIB[n - 1])) for n in N])
S_ring = np.array([np.log(float(LUC[n])) for n in N])
A = N * 4 * LNP

# verify tr(T^N) = Lucas
T = np.array([[1, 1], [1, 0]], dtype=object)
for n in [5, 10, 20]:
    tr = np.linalg.matrix_power(T, n).trace()
    print(f"tr(T^{n}) = {tr}  == L_{n} = {LUC[n]}: {tr == LUC[n]}")

D = np.sqrt(PHI + 2)
fit_open = np.polyfit(N[20:], S_open[20:] - N[20:] * LNP, 0)[0]
res_ring = S_ring - N * LNP
print(f"\nIDENTITY: phi*sqrt(5) = phi + 2 = D^2 = {D**2:.10f}")
print(f"  => ln F_(N-1) = N ln phi - 2 ln D + o(1)")
print(f"open sector:  subleading constant -> {fit_open:.4f}"
      f"  (-2 ln D = {-2*np.log(D):.4f})  <- TEE: -ln D per boundary!")
print(f"ring sector:  residual alternates sign, |res| = phi^-2N: "
      f"{np.sign(res_ring[:8]).astype(int)}")
print(f"  ring subleading constant -> {np.mean(res_ring[10:]):.4f} (~0,"
      f" no boundaries)")

fig = plt.figure(figsize=(16, 9))
gs = fig.add_gridspec(2, 3, height_ratios=[3, 2.6], hspace=0.42, wspace=0.3)

axa = fig.add_subplot(gs[0, :])
axa.plot(A, S_open, 'o-', color='gold', ms=4, label='open chain: ln F_{N-1}')
axa.plot(A, S_ring, 's-', color='teal', ms=4, label='ring (horizon): ln L_N')
axa.plot(A, A / 4, 'r--', lw=2, label='A/4')
axa.set(xlabel='A = N * 4 ln phi', ylabel='S',
        title='A) two sectors, one area law — the closed horizon counts LUCAS numbers')
axa.legend(); axa.grid(alpha=0.3)

axb = fig.add_subplot(gs[1, 0])
axb.semilogy(N, np.abs(S_open - A / 4), 'o', color='gold',
             label=f'open: const -2 ln D = {-2*np.log(D):.3f}')
axb.semilogy(N, np.abs(res_ring), 's', color='teal',
             label='ring: |+-phi^{-2N}|')
axb.semilogy(N, PHI ** (-2 * N), 'r--', label='phi^{-2N}')
axb.set(xlabel='N', ylabel='|subleading term|',
        title='B) subleading: constant vs alternating-exponential')
axb.legend(fontsize=8); axb.grid(alpha=0.3, which='both')

axc = fig.add_subplot(gs[1, 1])
axc.plot(N, res_ring, 'o-', color='teal')
axc.axhline(0, color='k', lw=0.5)
axc.set(xlabel='N', ylabel='ln L_N - N ln phi',
        title='C) the Lucas parity oscillation:\n+-phi^{-2N} alternating sign')
axc.grid(alpha=0.3)

axt = fig.add_subplot(gs[1, 2]); axt.axis('off')
axt.text(0, 1,
    "THE SECTOR THEOREM\n\n"
    "horizon = CLOSED edge\n"
    "=> Omega = tr(N_tau^N) = L_N\n\n"
    "S = A/4 + (-1)^N phi^{-2N}\n"
    "NO constant term at all —\n"
    "cleanest area law yet.\n\n"
    "IDENTITY: phi*sqrt5 = phi+2 = D^2\n"
    "open chain -> -2 ln D = TEE of\n"
    "TWO boundary points (-ln D each).\n"
    "Ring has none -> correction 0.\n"
    "v26's '-ln sqrt5' was really\n"
    "'-2 ln D': Binet normalization =\n"
    "boundary TEE.  Corrected.\n\n"
    "OPEN PROBLEM (v35):\n"
    "the spherical sector = string-net\n"
    "count on the phyllotactic\n"
    "triangulation.",
    fontsize=9, family='monospace', va='top', transform=axt.transAxes)

fig.suptitle('v34: the Lucas sector — closed-edge horizons count Lucas numbers, S = A/4 +- phi^{-2N}',
             fontsize=12)
plt.subplots_adjust(top=0.92)
plt.savefig('outputs/fraymus_v34_lucas.png', dpi=120)
print("\nsaved fraymus_v34_lucas.png")
