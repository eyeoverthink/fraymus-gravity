"""v24: collapse of the lapse — slicing-condition freeze.

v23 capped the Raychaudhuri blow-up by hand.  Real codes avoid it
with a SLICING condition: a 1+log-type lapse alpha that collapses
alpha -> 0 where focusing is strong, freezing the local clock.
This is the mechanism behind the v9 'frozen star' picture, arising
dynamically instead of being imposed.

Fields:  u (conformal), K (mean curvature), alpha (lapse)

  lap u = -e^{2u} (8 pi rho + K^2/4 - Lambda)   (constraint, v23)
  u_t   = -alpha K / 2
  K_t   = -alpha (K^2/2 + 4 pi rho')
  a_t   =  alpha^2 K          (1+log family, collapse convention:
                               negative K pulls the lapse down)

Where clumps collapse (K < 0), alpha dips -> u and K stop evolving
there -> a frozen region forms while the bulk keeps evolving.
alpha_min(t) is the collapse-of-lapse curve.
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
PM = 0.05

u = np.zeros((N, N))
K = np.zeros((N, N))
al = np.ones((N, N))
hist = {k: [] for k in ('Lam', 'umax', 'kmin', 'amin')}
NF = 260


def cic(pos):
    rho = np.zeros((N, N))
    ij = ((pos + L / 2) / dx).astype(int) % N
    np.add.at(rho, (ij[:, 0], ij[:, 1]), PM)
    return rho / dx**2


def solve_u(rho, K):
    u_l = np.zeros((N, N))
    for _ in range(14):
        e2u = np.exp(np.clip(2 * u_l, -8, 8))
        Q0 = 8 * np.pi * rho + K**2 / 4
        Lam = (e2u * Q0).sum() / e2u.sum()
        rhs = -e2u * (Q0 - Lam)
        rhs -= rhs.mean()
        u_new = np.fft.ifft2(np.fft.fft2(rhs) / (-K2)).real
        u_new -= u_new.mean()
        u_l = np.clip(0.5 * u_l + 0.5 * u_new, -3, 3)
    return u_l, Lam


fig = plt.figure(figsize=(15, 7))
axm = fig.add_subplot(1, 3, 1)
axl = fig.add_subplot(1, 3, 2)
axp = fig.add_subplot(1, 3, 3)


def update(i):
    global u, K, al, vel, pos
    rho = cic(pos)
    u, Lam = solve_u(rho, K)

    # lapse-weighted ADM evolution
    K = np.clip(K - al * (K**2 / 2 + 4 * np.pi * rho * 0.008) * DT * 3, -6, 6)
    u = np.clip(u - 0.5 * al * K * DT * 3, -3, 3)
    al = np.clip(al + al**2 * K * DT * 1.5, 0.02, 2.0)   # lapse collapse

    uy, ux = np.gradient(u, dx)
    def sample(F):
        ii = np.clip(((pos[:, 0] + L / 2) / dx).astype(int), 0, N - 1)
        jj = np.clip(((pos[:, 1] + L / 2) / dx).astype(int), 0, N - 1)
        return F[jj % N, ii % N]
    vel += np.stack([-sample(ux), -sample(uy)], 1) * DT * 4
    vel *= 0.999
    pos = (pos + vel * DT * 4 + L / 2) % L - L / 2
    vel = np.nan_to_num(vel); pos = np.nan_to_num(pos)

    for k, v in [('Lam', Lam), ('umax', u.max()), ('kmin', K.min()),
                 ('amin', al.min())]:
        hist[k].append(v)

    axm.clear()
    axm.contourf(X, Y, np.exp(np.clip(2 * u, -8, 8)), 30, cmap='inferno')
    axm.plot(pos[:, 0], pos[:, 1], '.', color='cyan', ms=2)
    axm.set(xlim=(-7, 7), ylim=(-7, 7), aspect='equal',
            title=f't={i} — e^{{2u}}')
    axm.axis('off')

    axl.clear()
    axl.contourf(X, Y, al, np.linspace(0, 1, 30), cmap='coolwarm')
    axl.set(xlim=(-7, 7), ylim=(-7, 7), aspect='equal',
            title=f'lapse alpha — min {al.min():.3f}')
    axl.axis('off')

    axp.clear()
    axp.plot(hist['amin'], color='darkblue', lw=2, label='alpha_min (lapse)')
    axp.plot(np.abs(hist['kmin']), color='navy', ls='--', lw=1.5,
             label='|K_min|')
    axp.plot(hist['Lam'], color='gray', lw=1, label='Lambda')
    axp.set(xlabel='frame',
            title='lapse collapse = dynamical frozen-star')
    axp.legend(fontsize=8); axp.grid(alpha=0.3)
    return []


FuncAnimation(fig, update, frames=NF, interval=40, blit=False).save(
    "outputs/fraymus_v24_lapse.gif", PillowWriter(fps=24))

print(f"final: alpha_min={hist['amin'][-1]:.3f}, u_max={hist['umax'][-1]:.2f}, "
      f"K_min={hist['kmin'][-1]:.2f}, Lambda={hist['Lam'][-1]:.3f}")
print("saved fraymus_v24_lapse.gif")
