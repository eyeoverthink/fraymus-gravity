"""v12: calibration — the real isotropic Schwarzschild metric.

Same Fermat machinery, but now the metric is Einstein-consistent:

    ds^2 = -f dt^2 + h dx^2
    f(r) = ((1 - M/2r)/(1 + M/2r))^2        (g_tt, lapse)
    h(r) = (1 + M/2r)^4                    (conformal spatial factor)
    n(r) = sqrt(h/f) = (1+M/2r)^3/(1-M/2r) (refractive index for light)

Isotropic coords cover only the exterior r_schw > 2M  (r_iso > M/2);
the horizon is at r_h = M/2.  GR targets:
    critical impact parameter b_crit = 3 sqrt(3) M ~ 5.196 M
    escape cone -> 0 exactly at r_h.
"""
import numpy as np
import matplotlib.pyplot as plt

M = 1.0
R_H = M / 2
LAUNCH_DISTANCE = 9.0


def impact_at_infinity(b_launch):
    """Convert a launch-plane offset using the local Schwarzschild index."""
    mass_ratio = M / (2 * np.hypot(LAUNCH_DISTANCE, b_launch))
    return b_launch * (1 + mass_ratio)**3 / (1 - mass_ratio)


def grad_lnn(pos):
    """Analytic grad ln n for the isotropic Schwarzschild metric.
    lnn = 3 ln(1+m) - ln(1-m), m = M/2r  ->
    d lnn/dr = -[3/(1+m) + 1/(1-m)] * m/r^2, radial."""
    r = np.hypot(pos[:, 0], pos[:, 1])
    mm = M / (2 * np.maximum(r, 1e-6))
    coef = -(3 / (1 + mm) + 1 / np.maximum(1 - mm, 1e-3)) * mm / np.maximum(r, 1e-6)**2
    return np.stack([coef * pos[:, 0], coef * pos[:, 1]], axis=1)


def rhs(s):
    pos, vel = s[:, :2], s[:, 2:]
    g_ = grad_lnn(pos)
    ax_, ay_ = g_[:, 0], g_[:, 1]
    vg = vel[:, 0] * ax_ + vel[:, 1] * ay_
    return np.stack([vel[:, 0], vel[:, 1],
                     ax_ - vg * vel[:, 0], ay_ - vg * vel[:, 1]], axis=1)


def rk4(s, dt):
    k1 = rhs(s); k2 = rhs(s + dt * k1 / 2)
    k3 = rhs(s + dt * k2 / 2); k4 = rhs(s + dt * k3)
    return s + dt * (k1 + 2 * k2 + 2 * k3 + k4) / 6


def run_beam(b_all, nsteps=2000, dt=0.03):
    s = np.zeros((len(b_all), 4))
    s[:, 0], s[:, 1], s[:, 2] = -LAUNCH_DISTANCE, b_all, 1.0
    hist = np.zeros((len(b_all), nsteps, 2))
    captured = np.zeros(len(b_all), bool)
    for k in range(nsteps):
        st = rk4(s, dt)
        bad = ~np.isfinite(st).all(axis=1)
        st[bad] = s[bad]
        st[captured] = s[captured]
        rr = np.hypot(st[:, 0], st[:, 1])
        newly = (rr < R_H + 0.08) & ~captured
        captured |= newly
        s = st
        hist[:, k] = s[:, :2]
    # rays still bound near the photon sphere at the end count as captured
    rr_end = np.hypot(hist[:, -1, 0], hist[:, -1, 1])
    captured |= rr_end < 1.6
    return hist, captured


def capture_bracket(b_all, captured, *, dt=0.03):
    """Refine the capture crossing and return a bracket at infinity."""
    lower = np.max(b_all[captured])
    upper = np.min(b_all[~captured & (b_all > lower)])
    launch_offsets = np.linspace(lower, upper, 81)
    _, refined = run_beam(launch_offsets, nsteps=round(60 / dt), dt=dt)
    lower = np.max(launch_offsets[refined])
    upper = np.min(launch_offsets[~refined & (launch_offsets > lower)])
    return impact_at_infinity(lower), impact_at_infinity(upper)


def main():
    b_all = np.linspace(3.0, 6.5, 36)
    hist, captured = run_beam(b_all)
    lower, upper = capture_bracket(b_all, captured)
    target = 3 * np.sqrt(3) * M
    print(f"b_crit(infinity) = [{lower / M:.6f}, {upper / M:.6f}] M; target = {target / M:.6f} M")

    # ---- escape cone vs observer radius ----
    R_LIST = np.linspace(LAUNCH_DISTANCE, R_H + 0.06, 50)
    NDIR = 180
    dirs = np.linspace(0, 2 * np.pi, NDIR, endpoint=False)
    cone = np.zeros(len(R_LIST))
    for i, robs in enumerate(R_LIST):
        s = np.zeros((NDIR, 4))
        s[:, 0], s[:, 1] = robs, 0.0
        s[:, 2], s[:, 3] = np.cos(dirs), np.sin(dirs)
        frozen = np.zeros(NDIR, bool)
        for k in range(500):
            st = rk4(s, 0.04)
            bad = ~np.isfinite(st).all(axis=1)
            st[bad] = s[bad]
            st[frozen] = s[frozen]
            rr = np.hypot(st[:, 0], st[:, 1])
            frozen |= (rr < R_H + 0.03) | bad
            s = st
        esc = np.hypot(s[:, 0], s[:, 1]) > LAUNCH_DISTANCE
        roll = np.roll(esc, 0)
        k = 0
        while k < NDIR and roll[k]:
            k += 1
        k2 = 0
        while k2 < NDIR and roll[-1 - k2]:
            k2 += 1
        cone[i] = np.degrees((k + k2) / 2 * (2 * np.pi / NDIR))

    # ---------- figure ----------
    fig = plt.figure(figsize=(16, 5.5))
    ax1 = fig.add_subplot(1, 3, 1)
    grid = np.linspace(-10, 10, 256, endpoint=False)
    X, Y = np.meshgrid(grid, grid)
    m = M / (2 * np.maximum(np.hypot(X, Y), 1e-6))
    v = np.clip(4 * np.log1p(m), -1, 3)
    ax1.contourf(X, Y, v, 40, cmap='inferno')
    th = np.linspace(0, 2 * np.pi, 200)
    ax1.plot(R_H * np.cos(th), R_H * np.sin(th), 'w--', lw=1.5,
             label=f'r_h = M/2 = {R_H}')
    for k in range(len(b_all)):
        ax1.plot(hist[k, :, 0], hist[k, :, 1], lw=0.5,
                 color='red' if captured[k] else 'cyan', alpha=0.6)
    ax1.set(xlim=(-10, 10), ylim=(-10, 10), aspect='equal',
            title=f"isotropic Schwarzschild rays (M=1)")
    ax1.legend(); ax1.axis('off')

    ax2 = fig.add_subplot(1, 3, 2)
    ax2.plot(impact_at_infinity(b_all) / M, captured, 'o', ms=4, color='darkred')
    ax2.axvspan(lower / M, upper / M, color='darkred', alpha=0.35, label='refined bracket')
    ax2.axvline(target / M, color='k', ls='--', label='target 3√3')
    ax2.set(xlabel="b(infinity) / M", ylabel="captured",
            title=f"capture threshold [{lower / M:.4f}, {upper / M:.4f}]M")
    ax2.legend(); ax2.grid(alpha=0.3)

    ax3 = fig.add_subplot(1, 3, 3)
    ax3.plot(R_LIST / R_H, cone, color='darkred')
    ax3.axvline(1.0, color='k', ls='--')
    ax3.set(xlabel="r_obs / r_h", ylabel="theta_c (deg)",
            title="escape cone closes AT the horizon")
    ax3.grid(alpha=0.3)
    plt.tight_layout()
    plt.savefig("outputs/fraymus_v12_schwarzschild.png", dpi=150)
    print("saved fraymus_v12_schwarzschild.png")

if __name__ == '__main__':
    main()
