"""v15: the combinatorial ladder — can ANY Fibonacci counting reach S ~ A?

v14 showed binary mode occupation gives S ~ ln A.  But winding-number
states admit richer countings.  The horizon circle has circumference
C = 4 pi M (areal R = 2M); take W = C as the total winding budget:

  subsets:      distinct Fibonacci parts -> cumulative Omega = W
                (Fibonacci numbers are COMPLETE: every integer is a
                distinct-Fib sum)            => S ~ ln W ~ ln A
  partitions:   unordered, multiplicity allowed   => S ~ ln^2 W
  compositions: ORDERED sums (paths on the S^1 fiber)
                c(W) = sum_n c(W - F_n)  ~  rho^{-W}
                => S ~ W ~ C ~ sqrt(A)   <- exponential in C!
  2D tiles:     one bit per 4 Planck areas => S = A/4  (the target)

The composition growth rate rho solves sum_n rho^{F_n} = 1 — a constant
set purely by the golden ratio.  We compute all counts exactly (big-int
DP) and fit each scaling.
"""
import numpy as np
import matplotlib.pyplot as plt
from fractions import Fraction

# ---------- Fibonacci parts 1,2,3,5,... ----------
FIBS = [1, 2]
while FIBS[-1] < 60000:
    FIBS.append(FIBS[-1] + FIBS[-2])
FIBS = np.array(FIBS)

M_MAX = 200.0
W_MAX = int(4 * np.pi * M_MAX)          # ~ 2513
parts = FIBS[FIBS <= W_MAX]

# ---------- exact DP counts ----------
# distinct subsets -> subsets summing to w
d = np.zeros(W_MAX + 1, dtype=object); d[0] = 1
for f in parts:
    for w in range(W_MAX, f - 1, -1):
        d[w] += d[w - f]
sub_cum = np.cumsum(d)                     # Omega_sub(<= w)

# unordered partitions (multiplicity allowed)
p = np.zeros(W_MAX + 1, dtype=object); p[0] = 1
for f in parts:
    for w in range(f, W_MAX + 1):
        p[w] += p[w - f]

# ordered compositions (log domain — counts are huge)
lc = np.full(W_MAX + 1, -np.inf); lc[0] = 0.0
for w in range(1, W_MAX + 1):
    lc[w] = np.logaddexp.reduce([lc[w - f] for f in parts if f <= w])

# ---------- the golden composition constant ----------
# solve sum_n rho^{F_n} = 1 on (0,1)
lo, hi = 0.5, 0.9999
for _ in range(200):
    mid = (lo + hi) / 2
    if (mid**FIBS).sum() > 1: hi = mid   # sum too big -> rho too big
    else:                     lo = mid
rho = (lo + hi) / 2
print(f"composition rate: rho = {rho:.6f}   ln(1/rho) = {-np.log(rho):.4f}")

# ---------- assemble curves vs A ----------
M = np.linspace(4, M_MAX, 400)
W = (4 * np.pi * M).astype(int)
A = 16 * np.pi * M**2

S_sub = np.log(sub_cum[W].astype(float))
S_par = np.log(p[W].astype(float))
S_cmp = lc[W]
S_BH  = A / 4

fig, ax = plt.subplots(1, 2, figsize=(13, 6))

ax[0].loglog(A, S_BH, 'r-', lw=2.5, label='Bekenstein-Hawking A/4  (slope 1)')
ax[0].loglog(A, S_cmp, color='orange', lw=2,
             label=f'compositions  S ~ {(-np.log(rho)):.3f}·C ~ A^0.5')
ax[0].loglog(A, S_par, color='gold', lw=2,
             label='partitions  S ~ ln²A')
ax[0].loglog(A, S_sub, color='cyan', lw=2,
             label='distinct subsets (Zeckendorf)  S ~ ln A')
ax[0].set(xlabel='horizon area A', ylabel='S = ln Omega',
          title='the combinatorial ladder: how far can Fibonacci counting climb?')
ax[0].legend(fontsize=9); ax[0].grid(alpha=0.3, which='both')

# fit slopes on log-log (upper half of range)
m = A > A.max() / 4
for nm, S in [('subsets', S_sub), ('partitions', S_par),
              ('compositions', S_cmp), ('BH', S_BH)]:
    sl = np.polyfit(np.log(A[m]), np.log(S[m]), 1)[0]
    print(f"log-log slope  {nm:13s}: {sl:.3f}")

# ---------- ratio panel ----------
ax[1].semilogx(A, S_cmp / S_BH, color='orange', lw=2,
               label='compositions / BH')
ax[1].semilogx(A, S_par / S_BH, color='gold', lw=2, label='partitions / BH')
ax[1].semilogx(A, S_sub / S_BH, color='cyan', lw=2, label='subsets / BH')
ax[1].axhline(1, color='r', ls=':')
ax[1].set(xlabel='A', ylabel='S / S_BH',
          title='even the best 1-D counting stays a factor ~sqrt(A) short')
ax[1].legend(fontsize=9); ax[1].grid(alpha=0.3)

plt.tight_layout()
plt.savefig('outputs/fraymus_v15_zeckendorf.png', dpi=120)
print("saved fraymus_v15_zeckendorf.png")
