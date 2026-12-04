"""v8: relativity suite — Shapiro delay, binary "GW" ripples, horizon capture.

A) SHAPIRO DELAY: coordinate travel time t = int n dl, n = e^{2u}, along
   straight rays vs flat path -> Delta t(b) peaks at the lens.

B) BINARY SOURCE: two equal masses on a fixed circular orbit. The second
   time-derivative of the quadrupole Q'' ~ -4 w^2 M r_b^2 cos(2wt) drives a
   scalar wave equation Psi_tt = lap Psi - damp Psi_t + S(x,t): ripples
   propagate outward at c=1. A distant observer sees a cos(2wt) waveform.

C) HORIZON: concentrate mass until e^{2u} is deep. Null rays
   r'' = 2 grad u - 2(r'.grad u)r' either escape or get captured into
   bound orbits (photon-sphere analogue); scan b -> capture cross-section.
"""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter
from fraymus import k2_grid, solve_poisson, bilinear

N, L = 256, 20.0
g = np.linspace(-L / 2, L / 2, N, endpoint=False)
X, Y = np.meshgrid(g, g)
dg = g[1] - g[0]
K2 = k2_grid(N, dg)
R2 = X**2 + Y**2


def mk_u(rho, umax):
    phi_N = solve_poisson(rho, K2)
    return -phi_N * (umax / np.abs(phi_N).max())


def grad_u(u):
    uy, ux = np.gradient(u, dg)
    return ux, uy


def null_rhs(pos, vel, ux, uy):
    gux = bilinear(ux, pos, dg, L)
    guy = bilinear(uy, pos, dg, L)
    vg = vel[:, 0] * gux + vel[:, 1] * guy
    ax = 2 * gux - 2 * vg * vel[:, 0]
    ay = 2 * guy - 2 * vg * vel[:, 1]
    return np.stack([vel[:, 0], vel[:, 1], ax, ay], axis=1)


def rk4(s, ux, uy, dt):
    p, v = s[:, :2], s[:, 2:]
    def f(st):
        return null_rhs(st[:, :2], st[:, 2:], ux, uy)
    k1 = f(s)
    k2 = f(s + dt * k1 / 2)
    k3 = f(s + dt * k2 / 2)
    k4 = f(s + dt * k3)
    return s + dt * (k1 + 2 * k2 + 2 * k3 + k4) / 6


# ================= A) SHAPIRO DELAY =================
u_w = mk_u(np.exp(-R2 / (2 * 1.0**2)), 0.12)
n_idx = np.exp(2 * u_w)
b_s = np.linspace(0.3, 9.0, 60)
delay = []
path = np.linspace(-9, 9, 2000)
for b in b_s:
    delay.append(np.trapezoid(n_idx[np.clip(np.searchsorted(g, path), 0, N - 1),
                                    np.clip(np.searchsorted(g, np.full_like(path, b)), 0, N - 1)]
                              - 1, path))
delay = np.array(delay)
delay -= delay[-1]          # reference: a far ray's baseline crossing time

figA, axA = plt.subplots(figsize=(10, 5))
axA.plot(b_s, delay, 'o-', color='teal')
axA.set(xlabel="impact parameter b", ylabel="Shapiro delay Δt = ∫(n−1)dl",
        title="A) coordinate time delay vs impact parameter — peaks at the lens")
axA.grid(alpha=0.3)
plt.tight_layout(); plt.savefig("outputs/fraymus_v8_shapiro.png", dpi=150)
print(f"A) Shapiro delay at b={b_s[0]:.1f}: {delay[0]:.3f} path-units")

# ================= B) BINARY RIPPLES =================
# subluminal source: orbital speed R_B*OMEGA must stay < c=1 or the
# wave equation gets Cherenkov-pumped and blows up.
NW = 128
gw = np.linspace(-L / 2, L / 2, NW, endpoint=False)
XW, YW = np.meshgrid(gw, gw)
dgw = gw[1] - gw[0]
K2W = k2_grid(NW, dgw)
R2W = XW**2 + YW**2

R_B, OMEGA, M = 1.5, 0.5, 1.0           # source speed = 0.75 < c
AMP = -4 * OMEGA**2 * M * R_B**2        # Q'' amplitude ~ -4 w^2 M r_b^2
SRC_SIG = 0.4
SRC_SCALE = 0.3 / abs(AMP)              # normalize source to peak ~0.3
DT_W, DAMPW, NST = 0.04, 0.03, 200
# sponge layer: damping rises toward edges so ripples radiate out, not wrap
SPONGE = DAMPW * (1 + 30 * (R2W / (L / 2)**2)**4)
Psi, Psi_prev = np.zeros((NW, NW)), np.zeros((NW, NW))
OBS = np.argmin((gw - 7.0)**2)
signal, src_hist = [], []

figB = plt.figure(figsize=(13, 5.5))
axw = figB.add_subplot(1, 2, 1)
axo = figB.add_subplot(1, 2, 2)
axw.set_aspect('equal'); axw.axis('off')
plt.tight_layout()


def src_field(t):
    a = OMEGA * t
    p1 = np.array([R_B * np.cos(a), R_B * np.sin(a)])
    p2 = -p1
    A = AMP * np.cos(2 * a)
    return A * SRC_SCALE * (
        np.exp(-(((XW - p1[0])**2 + (YW - p1[1])**2) / (2 * SRC_SIG**2)))
        + np.exp(-(((XW - p2[0])**2 + (YW - p2[1])**2) / (2 * SRC_SIG**2))))


def update_b(i):
    global Psi, Psi_prev
    t = i * DT_W
    for _ in range(3):
        t_ = t + _ * DT_W / 3
        S = src_field(t_)
        lap = np.real(np.fft.ifft2(-K2W * np.fft.fft2(Psi)))
        Psi_next = (2 * Psi - Psi_prev + DT_W**2 * (lap + S)
                    - SPONGE * DT_W * (Psi - Psi_prev))
        Psi_prev, Psi = Psi, np.clip(Psi_next, -20, 20)
    signal.append(Psi[OBS, NW // 2 + np.argmin(gw)])
    src_hist.append(AMP * np.cos(2 * OMEGA * t))
    axw.clear()
    v = np.abs(Psi).max() + 1e-9
    axw.contourf(XW, YW, Psi, 30, cmap='RdBu_r', vmin=-v, vmax=v)
    a = OMEGA * t
    axw.plot([R_B * np.cos(a), -R_B * np.cos(a)],
             [R_B * np.sin(a), -R_B * np.sin(a)], 'ko', ms=5)
    axw.set_title(f"binary orbit -> Psi ripples, t={t:.1f}")
    axw.set_aspect('equal'); axw.axis('off')
    axo.clear()
    s = np.array(signal)
    axo.plot(np.arange(len(s)) * DT_W, s / (np.abs(s).max() + 1e-9),
             color='teal', label='Psi at observer (7,0)')
    axo.plot(np.arange(len(s)) * DT_W,
             np.array(src_hist) / np.abs(AMP), '--', color='gray',
             label='source Q'' (scaled)')
    axo.set(xlabel='t', title='observed waveform ~ cos(2wt): quadrupole freq')
    axo.legend(fontsize=8); axo.grid(alpha=0.3)
    return []


FuncAnimation(figB, update_b, frames=NST, interval=40, blit=False).save(
    "outputs/fraymus_v8_binary.gif", PillowWriter(fps=20))
print("B) saved fraymus_v8_binary.gif")

# ================= C) HORIZON CAPTURE =================
u_h = mk_u(np.exp(-R2 / (2 * 0.6**2)), 1.4)   # deep well
ux_h, uy_h = grad_u(u_h)

NB2 = 40
b2 = np.linspace(0.05, 6.0, NB2)
s2 = np.zeros((NB2, 4))
s2[:, 0], s2[:, 1], s2[:, 2] = -9.0, b2, 1.0
hist2 = np.zeros((NB2, 1200, 2))
for k in range(1200):
    s2 = rk4(s2, ux_h, uy_h, 0.04)
    hist2[:, k] = s2[:, :2]

# capture: ray ends bound — still inside r<5 at the end of integration
# (transiting rays exit at x~+9 regardless of how sharply they bent)
captured = np.zeros(NB2, bool)
for k in range(NB2):
    rr = np.hypot(hist2[k, :, 0], hist2[k, :, 1])
    captured[k] = rr[-1] < 5.0
b_cap = b2[captured].max() if captured.any() else 0.0

figC, axC = plt.subplots(figsize=(9, 9))
axC.contourf(X, Y, u_h, 40, cmap='inferno')
for k in range(NB2):
    axC.plot(hist2[k, :, 0], hist2[k, :, 1], lw=0.6,
             color='red' if captured[k] else 'cyan', alpha=0.7)
axC.set(xlim=(-10, 10), ylim=(-10, 10),
        title=f"C) horizon capture: red=captured, cyan=escaped, "
              f"b_capture ~ {b_cap:.2f}")
axC.set_aspect('equal'); axC.axis('off')
plt.tight_layout(); plt.savefig("outputs/fraymus_v8_horizon.png", dpi=150)
print(f"C) capture cross-section b_capture ~ {b_cap:.2f} "
      f"({captured.sum()}/{NB2} rays captured)")
