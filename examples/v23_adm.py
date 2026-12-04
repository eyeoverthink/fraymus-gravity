"""v23: 3+1 ADM phase — conformally flat (exact in 2+1D).

In 2 spatial dimensions gamma_ij = e^{2u} delta_ij is GENERAL (no
gravitational waves / Weyl = 0 identically).  Variables:

  u  conformal factor        K  mean extrinsic curvature (A_ij ~ 0)

  Hamiltonian constraint:  lap u = -e^{2u} (8 pi rho + K^2/4 - Lambda)
      NONLINEAR elliptic — solved by damped Picard iteration.
      On a closed universe, Lambda is FIXED by the constraint itself
      (mean-zero condition: the closed universe self-determines its
      cosmological constant).
  Kinematics (geodesic slicing alpha=1):  u_t = -K/2
  Raychaudhuri focusing:                  K_t = -(K^2/2 + 4 pi rho)
  Matter: particles drift on -grad u (weak-field limit).

Physics: rho * e^{2u} is nonlinear — above a threshold the constraint
solve runs away -> collapse / trapped-region formation.  Watch the
Lambda the closed universe picks and the K focusing blow-up.
"""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter

N, L = 96, 20.0
g = np.linspace(-L / 2, L / 2, N, endpoint=False)
X, Y = np.meshgrid(g, g)
dx = L / N
kx = np.fft.fftfreq(N, dx) * 2 * np.pi
KX, KY = np.meshgrid(kx, kx)
K2 = KX**2 + KY**2
K2[0, 0] = 1.0

NPART = 250
DT = 0.02
rng = np.random.default_rng(9)
pos = rng.uniform(-4, 4, (NPART, 2))
vel = np.zeros((NPART, 2))
PM = 0.05                          # particle mass

u = np.zeros((N, N))
K = np.zeros((N, N))
Lam_hist, umax_hist, kmin_hist, rho_max_hist = [], [], [], []
NF = 260


def cic(pos):
    """cloud-in-cell density."""
    rho = np.zeros((N, N))
    ij = ((pos + L / 2) / dx).astype(int) % N
    np.add.at(rho, (ij[:, 0], ij[:, 1]), PM)
    return rho / dx**2


def solve_u(rho, K):
    """Damped Picard solve of  lap u = -e^{2u} (Q0 - Lambda)."""
    u_l = np.zeros((N, N))
    for _ in range(14):
        e2u = np.exp(np.clip(2 * u_l, -8, 8))
        Q0 = 8 * np.pi * rho + K**2 / 4
        Lam = (e2u * Q0).sum() / e2u.sum()     # self-consistent Lambda
        rhs = -e2u * (Q0 - Lam)
        rhs -= rhs.mean()
        u_new = np.fft.ifft2(np.fft.fft2(rhs) / (-K2)).real
        u_new -= u_new.mean()
        u_l = 0.5 * u_l + 0.5 * u_new
        u_l = np.clip(u_l, -3, 3)
        if np.abs(u_new).max() > 6:
            break                            # collapse: solve runs away
    return u_l, Lam


fig = plt.figure(figsize=(14, 7))
axm = fig.add_subplot(1, 2, 1)
axp = fig.add_subplot(1, 2, 2)
th_c = np.linspace(0, 2 * np.pi, 200)


def update(i):
    global u, K, vel, pos
    rho = cic(pos)
    u, Lam = solve_u(rho, K)

    # ADM evolution (geodesic slicing) — clip K: focusing is a real
    # Riccati blow-up; the toy caps it (trapped-region freeze)
    u = np.clip(u - 0.5 * K * DT * 3, -3, 3)
    K = np.clip(K - (K**2 / 2 + 4 * np.pi * rho * 0.008) * DT * 3, -6, 6)

    # matter drift on -grad u
    uy, ux = np.gradient(u, dx)
    def sample(F):
        ii = np.clip(((pos[:, 0] + L / 2) / dx).astype(int), 0, N - 1)
        jj = np.clip(((pos[:, 1] + L / 2) / dx).astype(int), 0, N - 1)
        return F[jj % N, ii % N]
    vel += np.stack([-sample(ux), -sample(uy)], 1) * DT * 4
    vel *= 0.999
    pos += vel * DT * 4
    pos = (pos + L / 2) % L - L / 2
    vel = np.nan_to_num(vel); pos = np.nan_to_num(pos)

    Lam_hist.append(Lam); umax_hist.append(u.max())
    kmin_hist.append(K.min()); rho_max_hist.append(rho.max())

    axm.clear()
    axm.contourf(X, Y, np.exp(np.clip(2 * u, -8, 8)), 30, cmap='inferno')
    axm.plot(pos[:, 0], pos[:, 1], '.', color='cyan', ms=2)
    axm.set(xlim=(-7, 7), ylim=(-7, 7), aspect='equal',
            title=f'ADM slice t={i} — Lambda={Lam:.3f}, K_min={K.min():.2f}')
    axm.axis('off')

    axp.clear()
    axp.plot(umax_hist, color='darkred', lw=1.5, label='max u (warp depth)')
    axp.plot(np.abs(kmin_hist), color='navy', ls='--', lw=1.5, label='|K_min|')
    axp.plot(Lam_hist, color='gray', lw=1, label='Lambda (self-determined)')
    axp.set(xlabel='frame', title='constraint solve: runaway = collapse')
    axp.legend(fontsize=8); axp.grid(alpha=0.3)
    return []


FuncAnimation(fig, update, frames=NF, interval=40, blit=False).save(
    "outputs/fraymus_v23_adm.gif", PillowWriter(fps=24))

print(f"final: u_max={umax_hist[-1]:.2f}, Lambda={Lam_hist[-1]:.3f}, "
      f"K_min={kmin_hist[-1]:.2f}, rho_max={rho_max_hist[-1]:.1f}")
print("saved fraymus_v23_adm.gif")
