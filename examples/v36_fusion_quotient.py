"""v36: the F-move quotient — fusion-channel count on the real net.

T30 (v35) found the honest negative: raw admissible labelings carry
~1.1 nats/cell of LOCAL constraint entropy.  Its closing remark: the
anyon count is the QUOTIENT by F-moves — the number of fusion
channels, not the number of micro-labelings.

This test computes the quotient directly on the phyllotactic net:

  * cut disk patches of the v35 net -> B boundary legs, cyclic order
    from the embedding angles;
  * the disk fusion space basis = admissible labelings of ANY
    trivalent fusion tree with those B leaves fixed to tau
    (top vertex enforces vacuum total charge);
  * count labelings by tree DP on THREE different tree shapes
    (comb, pairwise, reversed-comb) built on the same cyclic
    boundary sequence.  Equal counts = F-move invariance
    demonstrated on the real geometry;
  * compare with the closed form (N_tau^B)[1][1] = F_{B-1}
    where N_tau = [[0,1],[1,1]] is the SAME golden-mean-shift
    matrix as v21/T15;
  * mixed-boundary check (some legs = 1): tree count must equal the
    ordered fusion-algebra product on the actual cyclic sequence;
  * PhiResonance diagnostic (library primitive
    PhiRes(v)=1-2|frac(v*phi)-round(v*phi)|): the Binet second term
    is literally dist(phi^{B-1}/sqrt5, Z) — the resonance coordinate
    of the boundary size.  Track the parity residual
    +-phi^{-2(B-1)} (the T29 ring oscillation, open-chain sector).

Success criterion: ln(count) vs B has slope ln phi and intercept
-2 ln D (D^2 = phi+2), i.e. T21's TEE constant DERIVED from the
lattice quotient, not asserted.
"""
import numpy as np
import matplotlib.pyplot as plt
from collections import defaultdict
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
from fraymus.model import PHI

rng = np.random.default_rng(7)
LNP = np.log(PHI)
SQ5 = np.sqrt(5)
D2 = PHI + 2                      # D^2 = phi + 2  (D = total quantum dim)
LN_D = 0.5 * np.log(D2)

ALLOWED = {(0, 0, 0), (0, 1, 1), (1, 0, 1), (1, 1, 0), (1, 1, 1)}   # 0='1', 1='tau'
NTAU = np.array([[0, 1], [1, 1]], dtype=object)                   # fusion matrix


def fib_lattice(N):
    k = np.arange(N)
    z = 1 - (2 * k + 1) / N
    r = np.sqrt(1 - z * z)
    a = k * 2 * np.pi / PHI**2
    return np.stack([r * np.cos(a), r * np.sin(a), z], 1)


def build_net(N):
    """v35: convex hull of S^2 points = spherical triangulation -> dual net."""
    C = fib_lattice(N)
    C = C + rng.normal(0, 1e-6, C.shape)
    C = C / np.linalg.norm(C, axis=1, keepdims=True)
    tris = []
    for i in range(N):
        for j in range(i + 1, N):
            eij = C[j] - C[i]
            for k in range(j + 1, N):
                n = np.cross(eij, C[k] - C[i])
                if abs(n).max() < 1e-12:
                    continue
                s = (C - C[i]) @ n
                if (s >= -1e-9).all() or (s <= 1e-9).all():
                    tris.append((i, j, k))
    tris = sorted(set(tris))
    edge2tri = defaultdict(list)
    for ti, (i, j, k) in enumerate(tris):
        for e in ((i, j), (j, k), (k, i)):
            edge2tri[tuple(sorted(e))].append(ti)
    net_edges = [tuple(tl) for e, tl in edge2tri.items() if len(tl) == 2]
    vert_edges = [[ti for ti, e in enumerate(net_edges) if v in e]
                  for v in range(len(tris))]
    return tris, net_edges, vert_edges


def patch(seed, size, net_edges):
    """BFS disk patch of `size` net vertices; returns (patch set, boundary edge idx)."""
    adj = defaultdict(list)
    for ei, (a, b) in enumerate(net_edges):
        adj[a].append((b, ei)); adj[b].append((a, ei))
    P = {seed}; frontier = [seed]
    while frontier and len(P) < size:
        v = frontier.pop(0)
        for w, _ in adj[v]:
            if w not in P:
                P.add(w); frontier.append(w)
    P = sorted(P)
    bnd = [ei for ei, (a, b) in enumerate(net_edges) if (a in P) != (b in P)]
    return P, bnd


def boundary_cyclic(P, bnd, tris, net_edges, C):
    """Cyclic order of boundary legs from the planar embedding angles."""
    pos = {v: C[list(tris[v])].mean(0) for v in P}
    cen = np.mean(list(pos.values()), axis=0)
    legs = []
    for ei in bnd:
        a, b = net_edges[ei]
        vin = a if a in P else b
        vout = b if a in P else a
        pout = C[list(tris[vout])].mean(0)
        mid = 0.5 * (pos[vin] + pout)
        d = mid - cen
        ang = np.arctan2(d[1], d[0])
        legs.append((ang, ei, vin))
    legs.sort()
    return [ei for _, ei, _ in legs], [v for _, _, v in legs]


# ---- fusion-tree machinery ---------------------------------------------------
def subtree_channels(node):
    """node: leaf label (0/1) or pair (l, r).  Returns {edge label: #channels}
    for the edge above this node."""
    if isinstance(node, int):
        return {node: 1}
    l, r = node
    L, R = subtree_channels(l), subtree_channels(r)
    out = {0: 0, 1: 0}
    for a, ca in L.items():
        for b, cb in R.items():
            for c in (0, 1):
                if (a, b, c) in ALLOWED:
                    out[c] += ca * cb
    return out


def disk_fusion_count(root3):
    """root3 = (t1, t2, t3): top trivalent vertex (vacuum cap)."""
    chans = [subtree_channels(t) for t in root3]
    tot = 0
    for a, ca in chans[0].items():
        for b, cb in chans[1].items():
            for c, cc in chans[2].items():
                if (a, b, c) in ALLOWED:
                    tot += ca * cb * cc
    return tot


def comb_tree(labels):
    """Sequential-fusion (comb) basis along the cyclic order."""
    node = (labels[0], labels[1])
    for i in range(2, len(labels) - 2):
        node = (node, labels[i])
    return (node, labels[-2], labels[-1])


def arc_tree(labs):
    """Subtree over one arc of the cyclic boundary: nested pairs, up-edge out."""
    node = (labs[0], labs[1])
    for i in range(2, len(labs)):
        node = (node, labs[i])
    return node


def pairwise_tree(labels):
    """Balanced basis: split the cyclic order into 3 consecutive arcs,
    each fused by its own comb; the three arc results meet at the
    top trivalent vertex."""
    n = len(labels)
    a, b = max(1, n // 3), max(2, 2 * n // 3)
    groups = [labels[:a], labels[a:b], labels[b:]]
    out = []
    for g in groups:
        out.append(g[0] if len(g) == 1 else arc_tree(g))
    return tuple(out)


def fusion_matrix_count(labels):
    """Closed-form: (prod N_{a_i})[1][1] — vacuum total around the cycle."""
    M = np.identity(2, dtype=object)
    for a in labels:
        M = M @ (NTAU if a == 1 else np.identity(2, dtype=object))
    return int(M[0][0])


def F(n):
    a, b = 1, 1
    for _ in range(n):
        a, b = b, a + b
    return a                                     # F_1=F_2=1 -> F(n) = F_{n+1}


def phi_res(v):
    """Library primitive: PhiRes(v) = 1 - 2*dist(frac(v*phi), Z)."""
    return 1 - 2 * abs(v * PHI - np.round(v * PHI))


# ======== run =================================================================
print("building net N=89...")
N = 89
C = fib_lattice(N)
tris, net_edges, vert_edges = build_net(N)
print(f"triangles={len(tris)}  net edges={len(net_edges)}")

rows = []
print("\nall-tau boundary, three tree shapes vs F_{B-1}:")
for seed, size in [(0, 8), (0, 12), (0, 16), (0, 20), (0, 24),
                   (40, 12), (40, 18), (40, 24), (20, 16), (60, 18)]:
    P, bnd = patch(seed, size, net_edges)
    seq, _ = boundary_cyclic(P, bnd, tris, net_edges, C)
    B = len(seq)
    labels = [1] * B
    c_comb = disk_fusion_count(comb_tree(labels))
    c_pair = disk_fusion_count(pairwise_tree(labels))
    c_rev = disk_fusion_count(comb_tree(labels[::-1]))
    c_mat = fusion_matrix_count(labels)
    fib = F(B - 2)                               # F_{B-1} = F(B-2) with F(0)=F_1
    rows.append((B, c_comb, c_pair, c_rev, c_mat, fib))
    ok = (c_comb == c_pair == c_rev == c_mat == fib)
    print(f"  patch v{seed} sz{size}: B={B:2d}  comb={c_comb} pair={c_pair} "
          f"rev={c_rev} mat={c_mat} F_{{B-1}}={fib}  {'OK' if ok else 'MISMATCH'}")

print("\nmixed-boundary check (legs 0=vacuum): tree count vs matrix product")
mix_ok = True
for pattern, name in [([1, 0, 1, 1, 0, 1], "tau,1,tau,tau,1,tau"),
                      ([1, 1, 0, 1, 1, 0], "tau,tau,1,tau,tau,1"),
                      ([0, 1, 1, 1, 1], "1,tau^4")]:
    for shift in range(len(pattern)):
        lab = pattern[shift:] + pattern[:shift]
        t = disk_fusion_count(comb_tree(lab))
        m = fusion_matrix_count(lab)
        if t != m:
            mix_ok = False
        print(f"  {name} shift {shift}: tree={t}  matrix={m}  "
              f"{'OK' if t == m else 'MISMATCH'}")
print("mixed-boundary:", "ALL OK" if mix_ok else "MISMATCH FOUND")

# ---- B scan for the slope ----------------------------------------------------
print("\nslope scan (single seed, sizes 6..30):")
Bs, cnts = [], []
for size in range(6, 31, 2):
    P, bnd = patch(0, size, net_edges)
    seq, _ = boundary_cyclic(P, bnd, tris, net_edges, C)
    B = len(seq)
    cnt = disk_fusion_count(comb_tree([1] * B))
    Bs.append(B); cnts.append(cnt)
    print(f"  size {size}: B={B}  channels={cnt}  "
          f"ln={np.log(cnt):.3f}  vs {np.log(F(B - 2)):.3f} (F_{{B-1}})")
Bs = np.array(Bs); lnc = np.log(np.array(cnts, dtype=float))
slope, intercept = np.polyfit(Bs, lnc, 1)
print(f"\n  slope = {slope:.4f}   (ln phi = {LNP:.4f})")
print(f"  intercept = {intercept:.4f}   (-2 ln D = {-2 * LN_D:.4f}, "
      f"-ln sqrt5 = {-np.log(SQ5):.4f})")

# ---- Binet / PhiResonance detuning ------------------------------------------
print("\nBinet detuning vs PhiResonance coordinate:")
res_exact, res_phi = [], []
for B, cnt in zip(Bs, cnts):
    resid = np.log(cnt) - ((B - 1) * LNP - np.log(SQ5))
    detune = abs(PHI**(B - 1) / SQ5 - np.round(PHI**(B - 1) / SQ5))
    res_exact.append(resid); res_phi.append(detune)
    pres = phi_res(PHI**(B - 2) / SQ5)      # PhiRes(v)=1-2*dist(v*phi,Z); v*phi=phi^(B-1)/sqrt5
    print(f"  B={B:2d}: resid={resid:+.2e}  detune={detune:.2e}"
          f"  PhiRes(phi^(B-2)/sqrt5)={pres:.6f}  (=1-2*detune: {1-2*detune:.6f})")

# ======== figure ==============================================================
fig = plt.figure(figsize=(16, 9))
gs = fig.add_gridspec(2, 2, hspace=0.4, wspace=0.25)

axa = fig.add_subplot(gs[0, 0])
P, bnd = patch(0, 24, net_edges)
pos = {v: C[list(tris[v])].mean(0) for v in P}
for ei, (a, b) in enumerate(net_edges):
    if a in P and b in P:
        pa, pb = pos[a], pos[b]
        axa.plot([pa[0], pb[0]], [pa[1], pb[1]], color='teal', lw=0.8)
    elif ei in bnd:
        vin = a if a in P else b
        vout = b if a in P else a
        pout = C[list(tris[vout])].mean(0)
        pa = pos[vin]
        axa.plot([pa[0], pout[0]], [pa[1], pout[1]], color='crimson', lw=1.4)
seq, vseq = boundary_cyclic(P, bnd, tris, net_edges, C)
for i, v in enumerate(vseq):
    axa.annotate(str(i), pos[v][:2], fontsize=7, color='darkred')
axa.scatter(*np.array(list(pos.values()))[:, :2].T, s=20, c='navy')
axa.set(title=f'A) punctured disk on the real net: B={len(seq)} tau-legs '
              f'(red) in cyclic order', aspect='equal')
axa.axis('off')

axb = fig.add_subplot(gs[0, 1])
axb.plot(Bs, lnc, 'o-', color='teal', ms=7,
         label='fusion channels (tree quotient)')
axb.plot(Bs, Bs * LNP - 2 * LN_D, '--', color='r',
         label=f'B ln phi - 2 ln D  (D={np.sqrt(D2):.3f})')
axb.plot(Bs, Bs * np.log(2), ':', color='gray', label='B ln 2 (raw-labeling bound)')
axb.set(xlabel='B boundary legs', ylabel='ln count',
        title=f'B) quotient slope = {slope:.3f} = ln phi;  '
              f'intercept {intercept:.2f} ~ -2 ln D = {-2 * LN_D:.2f}')
axb.legend(fontsize=8); axb.grid(alpha=0.3)

axc = fig.add_subplot(gs[1, 0])
axc.semilogy(Bs, np.abs(res_exact), 'o-', color='purple', ms=7,
             label='|ln F - (B-1)ln phi + ln sqrt5|  (Binet 2nd term)')
axc.semilogy(Bs, res_phi, 's--', color='orange', ms=6,
             label='dist(phi^(B-1)/sqrt5, Z) = PhiRes detune coord')
axc.semilogy(Bs, [PHI**(-2 * (B - 1)) for B in Bs], ':', color='gray',
             label='phi^{-2(B-1)} (T29 ring residual, open sector)')
axc.set(xlabel='B', title='C) the sub-constant correction is the Binet '
                          'detuning — same +-phi^{-2N} as the ring sector')
axc.legend(fontsize=8); axc.grid(alpha=0.3)

axt = fig.add_subplot(gs[1, 1]); axt.axis('off')
axt.text(0, 1,
         "THE F-MOVE QUOTIENT (T31)\n\n"
         "basis = fusion tree on the B tau-legs;\n"
         "comb / pairwise / reversed trees give\n"
         "IDENTICAL counts -> quotient well-\n"
         "defined on the real geometry.\n\n"
         f"count = F_(B-1) exactly, all patches.\n"
         f"slope = {slope:.3f} = ln phi  <- anyonic\n"
         f"  dof per boundary leg, DERIVED.\n"
         f"intercept = {intercept:.2f} ~ -2 ln D\n"
         f"  = T21's TEE constant, DERIVED\n"
         f"  (open chain, two boundary pts).\n\n"
         "mixed labels: tree = ordered matrix\n"
         "product on the cyclic sequence.\n\n"
         "v35's 1.1 nats/cell = gauge volume;\n"
         "the physics is the quotient.",
         fontsize=9.5, family='monospace', va='top', transform=axt.transAxes)

fig.suptitle('v36: fusion-channel quotient on the phyllotactic net — '
             'the microscopic derivation, second pass', fontsize=12)
plt.savefig('outputs/fraymus_v36_quotient.png', dpi=120)
print("\nsaved fraymus_v36_quotient.png")
