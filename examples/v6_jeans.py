"""v6: structure formation from primordial jitter (Jeans instability).

No masses placed by hand.  3000 particles start uniform + a scale-invariant
noise field (P(k) ~ k^{-1} displacements — the 'quantum jitters stretched
into seeds').  Each step: CIC-bin rho, smooth, solve lap u = kappa rho,
kick particles along -grad u.  Gravity amplifies the right wavelengths:
filaments, then clusters.  The matter power spectrum P(k) is measured
each step — structure growth is the observable.
"""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter
from fraymus import bilinear, k2_grid, periodic_gradient, solve_poisson

N, L = 128, 20.0
g = np.linspace(-L / 2, L / 2, N, endpoint=False)
X, Y = np.meshgrid(g, g)
dg = g[1] - g[0]
K2 = k2_grid(N, dg)

NPART = 3000
SIGMA_SMOOTH = 0.9          # smoothing length in grid cells
DT, DAMP, SUBSTEPS, NF = 0.05, 0.9985, 2, 160

rng = np.random.default_rng(11)
initial_pos = rng.uniform(-L / 2, L / 2, (NPART, 2))

# scale-invariant-ish displacement field: random phases, P(k) ~ k^{-1}
kx = 2 * np.pi * np.fft.fftfreq(N, d=dg)
KX, KY = np.meshgrid(kx, kx)
KMOD = np.hypot(KX, KY); KMOD[0, 0] = 1.0
rnd = np.fft.fft2(rng.normal(size=(N, N)))
disp = np.real(np.fft.ifft2(rnd / np.sqrt(KMOD)))
disp /= np.abs(disp).max()
initial_pos += 0.6 * bilinear(disp, initial_pos, dg, L)[:, None]

SMOOTH = np.exp(-(KX**2 + KY**2) * (SIGMA_SMOOTH * dg)**2 / 2)
kappa = 0.55


def cic_rho(pos):
    rho, *_ = np.histogram2d(
        np.mod(pos[:, 1] + L / 2, L), np.mod(pos[:, 0] + L / 2, L),
        bins=N, range=[[0, L], [0, L]])
    return np.real(np.fft.ifft2(np.fft.fft2(rho) * SMOOTH))


def power_spectrum(rho):
    pk2d = np.abs(np.fft.fft2(rho - rho.mean()))**2
    km = KMOD.ravel(); pk = pk2d.ravel()
    bins = np.linspace(0, km.max(), 24)
    idx = np.digitize(km, bins)
    return bins, np.array([pk[idx == b].mean() if np.any(idx == b) else 0
                           for b in range(1, len(bins))]), bins[1:]


def simulate(frames=NF, substeps=SUBSTEPS):
    """Return one snapshot and density power spectrum per frame."""
    pos, vel = initial_pos, np.zeros_like(initial_pos)
    rho = cic_rho(pos)
    u = solve_poisson(rho, K2, kappa)
    snapshots = []
    for step in range(1, frames * substeps + 1):
        uy, ux = periodic_gradient(u, dg)
        acc = -np.column_stack((bilinear(ux, pos, dg, L), bilinear(uy, pos, dg, L)))
        vel = (vel + acc * DT) * DAMP
        pos = np.mod(pos + vel * DT + L / 2, L) - L / 2
        rho = cic_rho(pos)
        u = solve_poisson(rho, K2, kappa)
        if step % substeps == 0:
            _, pk, kb = power_spectrum(rho)
            snapshots.append((pos, u, rho, kb, pk))
    return snapshots


def main():
    snapshots = simulate()
    fig = plt.figure(figsize=(13, 8))
    axs = fig.add_subplot(2, 2, 1)
    axp = fig.add_subplot(2, 2, 2)
    axk = fig.add_subplot(2, 1, 2)
    plt.tight_layout()

    def draw(frame):
        pos, u, rho, _, _ = snapshots[frame]
        axs.clear(); axp.clear(); axk.clear()
        axs.scatter(pos[:, 0], pos[:, 1], s=0.4, c='w')
        axs.imshow(u, extent=(-10, 10, -10, 10), cmap='viridis', alpha=0.85,
                   origin='lower')
        axs.set(xlim=(-10, 10), ylim=(-10, 10),
                title=f"particles + potential — step {(frame + 1) * SUBSTEPS}")
        axs.axis('off')
        axp.contourf(X, Y, rho, 30, cmap='inferno')
        axp.set_title("density rho — structure forming"); axp.axis('off')
        indices = list(range(0, frame + 1, 40))
        if indices[-1] != frame:
            indices.append(frame)
        for order, index in enumerate(indices):
            _, _, _, kb, pk = snapshots[index]
            axk.loglog(kb[1:], pk[1:], lw=1.1,
                       alpha=0.3 + 0.7 * order / max(len(indices) - 1, 1))
        axk.set(xlabel="k", ylabel="P(k)",
                title="matter power spectrum growth (lighter -> later)")
        axk.grid(alpha=0.3, which='both')
        return []

    FuncAnimation(fig, draw, frames=len(snapshots), interval=70, blit=False).save(
        "outputs/fraymus_v6_jeans.gif", PillowWriter(fps=14))
    print(f"saved fraymus_v6_jeans.gif after {len(snapshots) * SUBSTEPS} steps")


if __name__ == '__main__':
    main()
