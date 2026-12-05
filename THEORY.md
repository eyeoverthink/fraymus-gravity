# Fraymus Field Theory — Axioms, Theorems, Open Problems

A toy harmonic-field / compact-dimension / conformal-metric framework built
iteratively in this repo (v1–v18). This document collects what the
experiments *proved* — each theorem is backed by a runnable check in
`examples/`. Items marked **[std]** reproduce known physics (consistency);
items marked **[new]** are statements derived inside the framework.

Constants: `phi = 1.618034`, `alpha = 2pi/phi^2 = 137.5 deg` (golden angle),
`F_n` = Fibonacci numbers, `w` = compact fiber coordinate.

---

## Axioms (what survived the experiments)

**A1 — Bundle structure.** The field lives on `base x fiber`: a 2-D/3-D
space times a compact circle `w ~ w + 2pi`, later promoted to a complex
fiber over `S^2` (Hopf bundle `S^3 -> S^2`). Motivation: the golden angle
is an *angular* step — it can only live on a compact direction. (v2, v17)

**A2 — Charge lattice = Z.** Fiber windings are quantized to integers by
single-valuedness — the Kaluza–Klein mechanism — and interactions force
the full integer tower (Theorem T11). Fibonacci selection is *excluded*.

**A3 — Couplings follow the golden ladder.** Mode amplitudes go as
`phi^-n` with constant log-spacing `ln phi = 0.4812`. Powers of phi are
closed under multiplication, so the ladder is algebraically consistent —
phi's legal home is structure constants, not quantum numbers. (v3, v18)

**A4 — Geometry is solved, not prescribed.** `laplacian(u) = kappa*rho`
(Poisson/Newtonian limit) with `ds^2 = e^{2u} dx^2` on the slice; for ray
physics, `g_00` gets its own job (v9 lapse / v12 isotropic Schwarzschild).

**A5 — Two-way loop.** Matter tells space how to curve; curved space
tells matter how to move. rho -> solve u -> forces -> new rho -> ...

---

## Theorems

**T1 — Irrational windings cut the slice; integers heal it.**
`sin(F_n phi theta)` is not single-valued around the origin (branch cut
through every 2-D slice). Requiring single-valuedness on `slice x S^1_w`
forces integer windings and integer w-charges; the golden angle survives
only as *constant* inter-mode phase offsets. The remaining singularity is
a vortex core (point defect), not a cut. **[new, v3]**
Check: `fraymus_v3_healed.png` — seam gone.

**T2 — Recurrence period `dw = phi^2`.**
All Fibonacci modes rephase simultaneously at `dw = 1/(alpha/2pi) = phi^2
= 2.618`. Self-overlap spectrum shows revivals exactly there. **[new, v2]**

**T3 — Gauss–Bonnet consistency.**
On the periodic grid `int K e^{2u} dA = -0.0001 ~ 0` for Poisson-sourced u.
Every negative-curvature well carries a compensating positive ring —
compact topology forbids one-way curvature. **[std check, v4]**

**T4 — Null geodesics deflect at exactly 2x the naive Newtonian ray.**
Fermat with `n = e^{2u}` (needs BOTH `g_00` and `g_ij` — each contributes
equally). Measured geodesic/Newtonian ratio **2.04** in the weak field —
the Eddington factor. Spatial geodesics alone give 6.5–12x (wrong physics,
instructive failure). **[std reproduced, v7]**

**T5 — A smooth conformal bump cannot trap light.**
0/40 rays bound for `u ~ 1.4` with `n = e^{2u}` alone: temporary
photon-sphere orbits, then slingshots. No horizon forms without
`g_00 -> 0`. **[new-ish theorem of the toy, v8C]**

**T6 — Lapse collapse forms a horizon; infall freezes.**
`f = 1 - 2u`, `n = e^u/sqrt(f)` diverges at `u = 0.5` -> true horizon
`r_h ~ 0.53`; 43/44 rays captured; accreted particles pile into a frozen
shell (frozen-infall picture). Coefficient inflated (`b_crit/r_h = 14.8`
vs 2.6) — mechanism right, metric toy. **[new mechanism, v9–v10]**

**T7 — Calibrated metric hits textbook capture cross-section.**
Isotropic Schwarzschild `n(r) = (1+M/2r)^3/(1-M/2r)`, analytic grad ln n:
`b_crit(inf) = 5.230M` vs `3 sqrt(3) M = 5.196M` — **ratio 1.007**.
Key subtlety: conserved impact parameter is `b_inf = n(r) r sin(psi)`,
so launch-plane b must be inflated by `n(9) ~ 1.245`. The Fermat engine
was exact all along. **[std reproduced to 0.7%, v12]**

**T8 — Hawking evaporation is a runaway M^-2 feedback.**
`dM/dt = -k/M^2` => `M^3` linear in t (fitted R^2 = 0.95; residual noise
= honest late accretion) and log-slope exactly **-2.00**; terminal flash
as the feedback diverges. Full lifecycle verified: accretion grows
`r_h = M/2` in real time. **[std reproduced, v13]**

**T9 — Dimensionality obstruction: a 1-D real fiber is classical.**
Three independent proofs in the framework:
- microstate counting on the horizon circle: `S ~ ln A` (binary) or
  `ln^2 A` (partitions) or `sqrt(A)` (ordered compositions — the best
  1-D counting, golden rate `rho = 0.5276` solving `sum rho^{F_n} = 1`)
- correlators: sign-outcomes on the fiber give the classical linear
  `E = -(1 - 2d/pi)` -> CHSH <= 2 exactly (Bell bound)
- entropy budget: `S_fib + S_rad` balloons during evaporation — the
  fiber can't hold the hole's information. **[new, v14–v16]**

**T10 — Hopf promotion: complex fiber over S^2 reaches the quantum bound.**
Spinor field `chi = (cos t/2, e^{i phi} sin t/2)` on `S^3 -> S^2` gives
`|<a|b>|^2 = cos^2(d/2)` (Malus, sampled), `E = -cos d`, CHSH -> **2.825
~ 2 sqrt(2)**; and a 2-D base can tile area — `S = A/4` unobstructed.
**[std geometry, new to framework, v17]**

**T11 — NO-GO: Fibonacci charge selection is algebraically impossible.**
Charged fields multiply and charges add: `q1 x q2 -> q1+q2`, so the
spectrum must be an additive semigroup. `{F_n}` isn't closed (`1+3=4`
not Fib); Zeckendorf completeness means its closure is ALL of Z —
120/120 integers in ~3 iterations. Real Gaunt coefficients confirm:
`Y_3 x Y_3 -> l3 in {0..6}` nonzero at every parity-allowed slot,
including non-Fibonacci 0,4,6. Consistent theory forces the full Dirac
tower. **[new, v18]**

**T12 — The golden ratio's legal home: couplings.**
`phi^-a x phi^-b = phi^{-(a+b)}` — powers of phi are a closed
multiplicative group with constant log-spacing `ln phi`. phi is a
structure constant of the theory, like theta or an RG eigenvalue —
it shapes amplitudes and resonances, never the charge set. **[new, v18]**

**T13 — Phyllotaxis microstates: the area law survives golden
quantization.**  (Staircase part CONDITIONAL on N = F_k — see T24.)  Golden-angle cells on the horizon sphere (spherical
Fibonacci lattice) are area-fair — measured cell-area dispersion
std/mean = 0.027 — so `S ∝ A` holds with no extra assumptions; the
v14–v16 dimensional wall is gone on a 2-D base.  If the cell count
quantizes to Fibonacci numbers, entropy becomes a golden staircase
hugging `A/4`: jumps at `M ∝ sqrt(F_n)`, relative step `-> sqrt(phi)`,
and worst-case undershoot `1/phi` (the Fibonacci gap ratio).  A
falsifiable-looking signature: BH entropy in golden quanta.
**[new, v19]**

**T14 — The merger trilogy.**  Two calibrated holes on a Peters-style
`a^4 = a0^4 - 4Ct` inspiral radiate quadrupole waves at `2*omega`:
far waveform chirps upward (rms x3 approaching merger — amp ~ a^-1,
freq ~ a^-3/2), then the remnant rings down damped.  The full
inspiral-merger-ringdown morphology is reproduced in the toy.
**[std morphology, v20]**

**T15 — The ladder IS the entropy.**  Hard-core lattice gas (no two
adjacent excited cells) on N sites is counted exactly by Fibonacci
numbers — verified by brute force to N=14 (`Omega_open = F_{N+2}`,
`Omega_ring = tr(T^N)` = Lucas numbers, `T = [[1,1],[1,0]]`).
Entropy/site -> **ln phi = 0.4812 — the same constant as the v3
coupling ladder's log-spacing.**  phi is the Perron eigenvalue of the
golden-mean shift (simplest subshift of finite type): the coupling
ladder is the topological entropy of the golden constraint, and the
subleading eigenvalue `-1/phi` decays as `phi^-2` per site — the v2
recurrence.  k-generalized constraints give the nacci constants
(0.481, 0.382, 0.322, ...) -> ln 2; phi is the minimal nontrivial
case.  **[std symbolic dynamics, new unification for the framework]**

**T16 — phi's three legal homes, unified.**  Frequency (ladder slope),
entropy (lattice-gas counting), and dynamics (transfer matrix) are
one object: the spectral data of `T`.  Golden structure in the model
is the **eigentheory of the adjacency constraint**, not a parameter.

**T17 — The ladder emerges dynamically.**  Scalar `Psi(x,y,w,t)` on
base x S^1 fiber with golden quasicrystal potential
`v(w) = sum phi^-n cos(F_n w)` under `Psi_tt = lap Psi + Psi_ww/R^2
- lam v Psi`: seeded with all energy in k=0, the excited-mode power
lands **100% on Fibonacci windings** k = +-F_n — the golden
potential is a perfect F_n filter; no non-Fibonacci mode is excited.
The ladder's measured slope (-2.87) is steeper than the naive
coupling ratio (-0.96) because KK mass denominators `1/k^2` modulate
the mixing — coupling structure selects WHICH modes, the mass tower
sets their weights.  **[new, v22]**

**T18 — Conformal 3+1 is exact in 2+1D, and the closed universe picks
its own Lambda.**  No gravitational waves in 2 spatial dims => every
slice is conformally flat, `gamma = e^{2u} delta` — not an
approximation.  The Hamiltonian constraint becomes the NONLINEAR
elliptic `lap u = -e^{2u}(8 pi rho + K^2/4 - Lambda)`, solvable on the
torus only when `Lambda = <e^{2u} Q0>/<e^{2u}>` — the constraint
fixes the cosmological constant self-consistently (Lambda drifted
0.80 -> 0.87 as structure formed).  Geodesic-slicing Raychaudhuri
`K_t = -(K^2/2 + 4 pi rho)` is a real Riccati blow-up: |K| grows
sigmoidally to the focusing singularity over ~70 frames — exactly the
caustic formation geodesic slicing is known to hit, capped here as
the toy's trapped-region criterion.  **[std structure, new toy
implementation, v23]**

**T19 — Collapse of the lapse: the frozen star arises from the
slicing.**  Adding a 1+log-type lapse `alpha_t = alpha^2 K` to the
v23 system: at collapse sites (K < 0) the lapse plummets
(0.03 < alpha_min < 0.1 observed), locally freezing u and K evolution
while the bulk keeps evolving.  Frozen regions form DYNAMICALLY —
the internal picture of the v9 frozen-star, generated by the slicing
condition rather than imposed.  The slice 'slows down' where gravity
wins: time stops first, geometry follows.  **[std mechanism, new toy
implementation, v24]**

**T20 — The golden ratio is a real quantum dimension.**  Fibonacci
anyons (`tau x tau = 1 + tau`) have fusion matrix `N_tau =
[[0,1],[1,1]]` — the SAME matrix as the v21 golden-mean shift and the
v3 coupling ladder.  Verified: fusion-space dims are `F_{n-1}`/`F_n`
exactly; topological entropy per anyon -> **ln phi = 0.4812** (third
appearance of the constant); `d_tau = phi`; F-symbol entries are
`1/phi, 1/sqrt(phi)`; R-symbols are pentagon phases
`e^{+-4pi i/5, 3pi i/5}`.  Braid orbit on the qubit space is dense
(max gap 0.0004) because the eigenphase ratio is irrational — the
v2 'most irrational => never closes' property is literally what makes
Fibonacci braiding UNIVERSAL for quantum computation (candidate
platform: nu = 12/5 FQH).  **[std anyon theory, new synthesis]**

**T21 — The golden TEE correction: S = A/4 - n_c ln D.**  Placing
one tau-anyon per golden cell (v19 x v25): microstates = fusion
channels Omega = F_{N-1}, so `S = ln F_{N-1}`.  CORRECTED by T29:
the Binet expansion gives `ln F_{N-1} = N ln phi - ln(phi sqrt5)`
and the identity `phi sqrt5 = phi + 2 = D^2` turns the constant
into `-2 ln D` — i.e. -ln D PER BOUNDARY POINT of the fusion
chain, exactly the topological TEE structure (gamma = ln D per
boundary component, D = sqrt(phi+2) = 1.902).  An open chain has
two boundaries; a closed ring (T29) has none.  Consistency with
the A/4 slope fixes the golden cell area `A_cell = 4 ln phi =
1.925 l_p^2` (vs the bits-value `4 ln 2 = 2.77`).  The Fibonacci
staircase of v19 reads as Fibonacci ANYON POPULATION jumps.
**[framework-derived, v26; corrected v34]**

**T22 — Golden thermodynamics: mass ladder, burst evaporation,
emergent T ~ 1/M.**  (CONDITIONAL on the N = F_k conjecture — see T24.)
N = F_k cells quantize the mass spectrum:
`M_k = sqrt(F_k ln phi / 4pi)`, `M_{k+1}/M_k -> sqrt(phi)` (measured
1.272020).  Evaporation descends the ladder in discrete bursts, each
radiating fraction `1 - 1/sqrt(phi) = 0.213849` of remaining mass
(~21% quanta), successive burst energies in ratio `1/sqrt(phi)`.
Per-burst temperature `T_k = dM_k/dS_k` (with `dS_k = F_{k-2} ln phi`)
satisfies `T*M -> phi^2(1-phi^{-1/2})/(4pi) = 0.0446 = 1.12 x` the
Hawking product `1/(8pi)` — the prefactor is a secant-vs-endpoint
evaluation artifact, resolved in T33 — **T ~ 1/M EMERGES from
combinatorics**, not input.  Log-correction audit: `ln F_n = n ln phi - ln sqrt5 +
ln(1 - (-1)^n phi^{-2n})` — the residual is exponential (phi^{-2n},
measured to the float64 floor) with ALTERNATING sign (Lucas parity),
so the coefficient of `ln A` is ZERO vs the `-3/2` of LQG/Cardy
counting — a falsifiable difference from standard microstate counts.
**[framework-derived, v27]**

**T23 — The golden category is IDENTIFIED: it is (G2)_1.**  Complete
modular data computed: `S = (1/D)[[1,phi],[phi,-1]]` with
`D = sqrt(phi+2)`, `T = diag(1, e^{4 pi i/5})`.  Verified: `S^2 = I`;
the Verlinde formula regenerates `tau x tau = 1 + tau` from S alone;
`(ST)^3 = Theta I` with `Theta = e^{i 7pi/10}` exactly -> the
Gauss-Milgram sum yields chiral central charge `c = 14/5 mod 8`
(measured 2.8000).  This modular data is precisely the (G2)_1 WZW
category (equivalently (F4)_1) — the Wess-Zumino-Witten model of an
EXCEPTIONAL Lie group at level 1, `c = 14k/(k+4)`.  The quantum
dimension of G2's 7-dimensional fundamental at level 1 IS phi: the
golden ratio is not an arbitrary parameter, it lives inside
exceptional Lie theory.  If the horizon is the edge of this phase,
its chiral edge CFT has `c = 14/5` -> quantized thermal Hall
conductance `kappa = (14/5) kappa_0 T` (kappa_0 = pi^2 k_B^2/3h).
**[std category theory, new synthesis, v28]**

**T24 — AUDIT: Fibonacci population quantization is conjecture, not
derivation.**  Adversarial test: measured nearest-neighbor-distance
CV of the golden-angle spherical lattice for EVERY N in [180,1200].
Fibonacci counts show NO systematic uniformity advantage — percentiles
86 (233), 80 (610), 19 (377), 9 (987).  The golden angle makes ALL N
fair; that is why it is the standard low-discrepancy sampler.
**Consequence — the claims split:**
- UNCONDITIONAL (need only "one tau-anyon per cell", valid for every
  integer N since Omega = F_{N-1} for all N): S = A/4 - ln sqrt5,
  cell area 4 ln phi, zero ln-A term, modular data/c = 14/5.
- CONDITIONAL on the N = F_k conjecture: mass ladder (T22) and the
  ~21% burst spectrum.  Only candidate mechanism: Fibonacci-sized
  transitions are self-preserving (F_k - F_{k-1} = F_{k-2}) —
  consistent, not derived.  Status: upgraded by T34 — lattice
  coherence records select exactly N = F_k (extremal principle;
  a full dynamics remains open).
**[audit theorem, v29]**

**T25 — The canonical ensemble does not exist; microcanonical is
forced.**  The grand-canonical partition function
`Z(beta) = sum_N F_{N-1} e^{-beta M_N}` DIVERGES at every
temperature: the summand `aN - beta c sqrt(N)` (a = ln phi,
c = sqrt(ln phi/4pi)) is convex — the saddle is a minimum and the
tail grows without bound.  Degeneracy exponential in area always
beats a Boltzmann factor in sqrt(area).  This is the EXACT
pathology of real black holes (negative heat capacity kills the
canonical ensemble) reproduced with the same mechanism.  With a
box cutoff, Z pins to a boundary layer ~1/ln phi ~ 2 states wide
with O(1) offset `ln phi^2 = 0.962` (measured 0.962 — the
geometric tail of phi^{-j} weights sums to phi^2); the ln-A
coefficient stays ~0 (measured -0.001).  => The T22 zero-log-term
prediction STANDS, strengthened: the alternative ensemble is
impossible, not merely unchosen.  **[framework-derived, v30]**

**T26 — The golden remnant: evaporation ends at a unique
zero-entropy state.**  Omega(N) = F_{N-1} has a floor: N=1 gives
F_0 = 0 (a lone tau can never fuse to vacuum — not a state);
N=2 gives F_1 = 1 — tau x tau -> 1 is allowed since tau is
self-dual (C = S^2 = I, verified v28).  Both descents (Fibonacci
staircase and unrestricted) terminate at N = 2: a remnant with
EXACTLY ONE microstate, S = 0, M_rem = sqrt(2 ln phi/4pi) = 0.277
(18.3% of the N=60 initial mass; 81.7% radiated).  Radiated
entropy totals the initial S0 exactly; the golden Page curve
(radiated vs remaining) turns over at burst 1 of the Fibonacci
cascade.  Toy answer to the information problem: the final state
is unique — no degenerate remnant sector exists to hide
information in.  Honest caveat: unitarity is restored by the
construction of the counting, a worked example rather than a
proof.  **[framework-derived, v31]**

**T27 — The cloak and the hole: transformation optics and collapse
are one math.**  Transformation optics says materials can mimic
curved space (epsilon' = J eps J^T/det J); the framework's conformal
factor e^{2u} IS a refractive index, and the conductivity cloak's
div(sigma grad u) = 0 is the v4 elliptic family.  Demonstrated:
physical rays = F(straight virtual rays) under the Pendry blow-up
map r = R1 + (R2-R1)r'/R2 hug the cavity and exit unshifted — and a
GOLDEN-power map r ~ (r'/R2)^phi cloaks identically (any monotone
map does; phi supplies no advantage here — honest negative).  The
singular dictionary: the cloak's det J -> 0 at the inner boundary
is the same singular limit as the v24 lapse collapse alpha -> 0;
cavity <-> horizon, virtual point <-> singularity, regularized maps
<-> capped lapse.  The black hole is the cloak run to its maximal
singular limit: instead of guiding rays around, it captures them
(v12 physics).  **[synthesis with std transformation optics, v32]**

**T28 — The category is fully verified from within: pentagon exact,
R-symbols DERIVED.**  The Fibonacci F-symbol `M = [[phi^-1,
phi^-1/2],[phi^-1/2, -phi^-1]]` satisfies the Mac Lane pentagon
equation for ALL 50 valid channel-tuples with max deviation 1e-16.
More: leaving `R^{tt}_1, R^{tt}_t` as unknown phases and scanning
the phase torus for zeros of the hexagon residual returns a UNIQUE
solution `(e^{0.8 pi i}, e^{1.4 pi i}) = (e^{4 pi i/5},
e^{-3 pi i/5})` — the literature R-symbols emerge as OUTPUTS of
consistency, not inputs (plus the complex-conjugate mirror
chirality).  Status: S verified (v28), T verified (v28), F verified
(v33), R derived (v33).  The category's entire data is either
checked against or produced by its defining coherence equations.
**[std category theory, new internal audit, v33]**

**T29 — The sector theorem: a closed-edge horizon counts LUCAS
numbers, S = A/4 + (-1)^N phi^{-2N}.**  Periodic fusion chains of
tau-anyons are counted by `Omega_ring(N) = tr(N_tau^N) = phi^N +
(-phi)^{-N} = L_N` — Lucas numbers (the ring sector of the v21
golden-mean shift, same matrix).  `ln L_N = N ln phi +
ln(1+(-1)^N phi^{-2N})`: the area law with NO constant term, only
an alternating parity oscillation — the SAME +-phi^{-2N} residual
found in v27, one phenomenon in two sectors.  Boundary counting:
open chain -> -2 ln D (one -ln D per boundary, D^2 = phi+2;
identity phi sqrt5 = phi+2 verified to 1e-15); ring -> 0.
The model's entropy is robust to boundary topology at
O(phi^{-2N}).  Spherical sector = string-net count on the
phyllotactic triangulation — OPEN (the microscopic derivation).
**[framework-derived, v34]**

**T30 — The microscopic test: raw string-net labelings carry
~1.1 nats/cell, NOT ln phi.**  The Fibonacci string-net on the
golden sphere was built honestly: phyllotactic cells -> spherical
Delaunay (convex hull, 2N-4 triangles, 3N-6 edges) -> dual
trivalent net with vertex rule {0,2,3 tau-edges} = fusion
admissibility of the (G2)_1 data (F and R from T28/v33).
Counting admissible labelings by thermodynamic integration
(ln Omega = E ln2 - integral <E> d beta, Metropolis with
delta-evaluation) gives ln Omega/N = 1.09-1.12 nats/cell
(stable across N = 55, 89, 144), matching the naive local
estimate 3 ln2 - 2 ln(8/5) = 1.14 — NOT ln phi = 0.481.
Boundary-leg growth: ln(count) vs B slope 1.24/leg, again local
counting, not phi^B.  VERDICT (honest negative): the raw
configuration count is LOCAL constraint entropy; the anyonic
ln phi per dof lives in the QUOTIENT by F-moves (labelings
related by the F-matrix are one physical state), not in the
constraint count.  This resolves audit point (C) consistently:
cells carry anyons as TOPOLOGICAL degrees of freedom — the
framework's claim was never that cells = micro-labelings, and a
raw count of ln phi per cell would in fact have been suspicious.
Remaining microscopic question: count fusion channels (paths in
the fusion tree modulo F), which IS the boundary-leg sector —
the correct microscopic statement is that a punctured sphere
with B tau-legs has dim = F_{B-1} fusion states (T21 counting),
and the lattice merely provides the arena.  **[framework-derived
audit, honest negative, v35]**

**T31 — The quotient count: punctured-disk fusion channels =
F_{B-1} ON the real net, slope ln phi, intercept -2 ln D.**  T30
said the anyon count lives in the F-move quotient; v36 computes
it.  Disk patches of the v35 dual net carry B boundary legs
(cyclic order from embedding angles); the fusion-space basis is
labelings of a trivalent fusion tree on those legs, counted by
tree DP with the v25/v35 admissibility data.  Three different
tree shapes on the same cyclic boundary — comb (sequential
fusion), 3-arc balanced, reversed comb — give IDENTICAL counts
on every patch = the closed form `(N_tau^B)[1][1]` = F_{B-1},
where N_tau = [[0,1],[1,1]] is the SAME golden-mean-shift
matrix as v21/T15.  That tree-independence IS F-move invariance
demonstrated on the real geometry.  Mixed-boundary labelings
(some legs = 1) match the ordered fusion-matrix product on the
actual cyclic sequence for every shift — the embedding order is
the fusion order.  `ln count` vs B: slope 0.4811 = ln phi
(the anyonic dof per boundary leg, DERIVED from the lattice)
and intercept -1.285 ~ -2 ln D = -1.286 — T21's TEE constant
recovered from the quotient, closing T30's open item.  The
sub-constant correction is the Binet detuning
`dist(phi^{B-1}/sqrt5, Z)` = the library's PhiRes coordinate:
`PhiRes(phi^{B-2}/sqrt5) = 1 - 2*detune` exactly; its parity
oscillation is the open-chain image of T29's `+-phi^{-2N}` ring
residual.  Net of T30+T31: raw labelings carry ~1.1 nats/cell
of gauge volume; the physical anyon entropy `B ln phi - 2 ln D`
is the quotient — both halves now computed on the golden sphere.
**[framework-derived, v36]**

**T32 — Toy holography: the fusion-space entropy is a pure
boundary function.**  T31's count `S = ln F_{B-1}` depends ONLY
on B: patches of different interior sizes but equal boundary-leg
count carry identical entropy — an area law, not a volume law.
The legs crossing dR are the "area": the fit
`S = B ln d_tau - 2 ln D` is literally the Ryu-Takayanagi form
`min-cut x ln d_tau - (boundary points) ln D`, with the
topological TEE constant as the subleading term.  Contiguous-arc
entanglement (arc of m legs in a B-leg boundary, uniform channel
ensemble): the cut-sector probabilities converge to
`p_a = d_a^2/D^2 = |S_{0a}|^2` — the first row of the T23 modular
S-matrix squared IS the vacuum entanglement spectrum;
`S_arc -> 0.590` nats, O(1), independent of arc length.  In the
toy, holography is not an axiom but a theorem of the counting.
(Referee caveat: `S = ln F_{B-1}` is a Hilbert-SPACE dimension
count, not a von Neumann entropy; the RT analogy holds because
the arc sector probabilities were computed in the uniform
channel ensemble — stated for honesty.)
**[framework-derived, v37]**

**T33 — The T*M prefactor is a secant-vs-endpoint bookkeeping
artifact.**  T22's `T_k = dM/dS` is a SECANT slope over one ladder
rung; v27 multiplied it by the endpoint mass `M_k`, giving
`2 phi^2 (1 - phi^{-1/2})/(8 pi) = 0.0446 = 1.12 x` Hawking.
Hawking's `1/(8 pi M)` is a TANGENT.  Evaluating the same T_k at
the other endpoint gives 0.880 — Hawking sits INSIDE the bracket.
At the geometric mean the product is 0.993 x, at the entropy
midpoint 1.007 x, and at the mean-value point
`M* = dS/(8 pi dM) = 0.8931 M_k` it equals `1/(8 pi)` EXACTLY —
guaranteed to exist in every rung since `S = A/4 - 2 ln D` is
smooth (T21/T31).  The 12% was never a discrepancy: it encodes
where the mass sits in the burst interval.  The residual ~0.7%
between midpoint conventions is a genuine discreteness correction
of order the ladder's fractional spacing `1 - phi^{-1/2}`.
**[framework-derived, v38]**

**T34 — Record-resonance stationarity: the horizon count is a
record of lattice coherence.**  Define coherence by the library
primitive `PhiRes(N) = 1 - 2 dist(N phi, Z)`.  The best-
approximant theorem (continued fractions, 2nd kind): for all
`N < F_{k+1}`, `dist(N phi, Z)` is minimized at `N = F_k` — i.e.
`PhiRes(N) <= PhiRes(F_k)`, verified exhaustively to `N = 2583`.
Record highs of PhiRes occur EXACTLY at `N = F_k`; non-Fibonacci
semiconvergents score high but are never records (threshold
gating alone admits impostors — record-taking is the correct
rule).  Exact residual: `F_k phi - F_{k+1} = (-1)^{k+1} phi^{-k}`
— alternating Lucas parity, the same family as T29's `+-phi^{-2N}`
ring residual and T31's Binet detuning.  Any coherence-increasing
relaxation stalls at a record => stationary counts are F_k.
Scope: this is an EXTREMAL selection principle — a complete
dynamical derivation (which N a given dynamics lands on) remains
open — but the conditional theorems T22/T27 now rest on a
stationarity rule rather than bare assumption.
**[framework-derived (extremal principle), v39]**

**T35 — The dynamical selection: record-latched birth-death.**
Attempt 1 (HONEST NEGATIVE): coherence-gated state-weighting
`pi(N) ~ r^N e^{2 beta PhiRes}` concentrates on ALL local maxima —
but semiconvergent traps outnumber records ~20:1 with deficits
`~ phi^{-k}` that vanish as N grows, so the Fibonacci share
saturates below 1 at any beta (measured: 0.26 -> 0.68 for
beta 2 -> 16, evaporating chain).  The defect is units: raw
detuning is measured in absolute phase, but an N-cell lattice
resolves phase only to `1/N`.
Attempt 2: the resolution-normalized landscape
`Q(N) = N dist(N phi, Z)` (the Markov coordinate) — Fibonacci N
pin to the universal floor `1/sqrt5 = 0.4472` while EVERY
non-Fibonacci `N >= 1.7508` — a hard `3.9x` gap that NEVER
decays.  Sharper (verified to N = 10^5): the non-convergent
infimum converges to `Q* ~ 1.7889`, attained by the explicit
extremal family `F_k + F_{k-3}` (N = 6, 16, 42, 110, 288, 754,
...) — the second Markov level of the golden lattice.  The working rule is then RECORD-LATCHING: off-floor
populations decohere; updates latch only at records.  State
space = `{F_k}` exactly; a rung transition `k -> k-1` emits
`F_{k-2}` cells = the T22 21% burst; evaporation descends
rung-by-rung and terminates at `F_3 = 2`, the `Omega = 1`, `S = 0`
remnant of T28/T31.  `N = F_k` is now selected by a dynamical
rule — coherence records are the only latchable populations.
Residual openness: latching is imposed as a two-timescale
separation (fast decoherence vs slow drift), not yet derived
from microscopic net dynamics.
**[framework-derived + one honest negative, v40]**

**T36 — The decoherence mechanism: seam localization on the
Fibonacci-quasicrystal ring.**  The closed edge is a ring of N
golden-angle cells; the three-gap theorem gives exactly TWO gap
sizes at `N = F_k` (a perfect Fibonacci-chain periodic
approximant) and a third size — `a + b`, a merged bond — at every
other N: a SEAM DEFECT.  Tight-binding on the ring with metric
hopping `t ~ 1/gap`: mean participation ratio
`PR = 1/Sum|psi|^4` has LOCAL MAXIMA at every Fibonacci count
(7/7 verified to N=233); the band-edge state spans `~0.8N` at
records vs `~3 sites` at traps (PR ratio 2.7x); off-record rings
host 4.6 seam-localized states (PR<8) per ring vs 1.8 at records.
An edge mode at off-record N scatters at the seam each winding
and drains into localized states; at `N = F_k` the mode is
delocalized and persistent.  The T35 latching assumption is
thereby DERIVED: a coherent (latchable) edge exists iff the ring
closes seamlessly — `N = F_k`.  One mechanism completes the
chain: PhiRes extremality (T34) = Markov-floor separation (T35)
= quasicrystal commensuration (T36).
**[framework-derived, v41]**

**T37 — The golden Page curve: a QUANTIZED entanglement peak.**
Descending the T35 rung ladder, each burst `k -> k-1` emits one
quantum carrying `e_k = F_{k-2} ln phi` (shrink factor 1/phi per
rung — the first burst alone carries `1/phi^2 = 38.2%` of S_0:
front-loaded radiation).  In the random-state model
`E = min(R, S)`: the turnover `R = S` at `F_k = F_K/2` is jumped
by the discrete ladder — the two rungs straddling it
(`F_{K-1} = phi^{-1} F_K` and `F_{K-2} = phi^{-2} F_K`) BOTH give
`E = phi^{-2} S_0`, since `1 - phi^{-1} = phi^{-2}` is the golden
identity.  E_max = S_0/phi^2 = 38.2%, FLAT over two rungs — the
continuum Page value S_0/2 is unreachable.  The cascade then
dumps to the remnant F_3 (Omega = 1, S = 0), returning E to zero
exactly.  Falsifiable discriminator: peak entanglement fraction
`1/phi^2` vs `1/2` — a discrete-lattice signature that would
survive in any geometric-run ladder model.
**[framework-derived, v42]**

---

## Why everything settles to `2 sqrt(2)` (the v16 answer)

Tsirelson's bound: CHSH `S <= 2 sqrt(2)` for any quantum theory.
Mechanism: correlators are unit-vector inner products; the optimum
places four settings `pi/4` apart, giving `S = 4 cos(pi/4) = 2 sqrt(2)` —
the square's diagonal (classical = side `2`, algebraic limit = `4`).
Operator view: `B^2 = 4I + [A1,A2][B1,B2]`, `||B^2|| <= 8`, saturated at
maximal commutators => 2-sqrt(2) is **maximal incompatibility**.
Deep view: information causality / macroscopic locality single out
exactly this value — the most nonlocality consistent with non-trivial
information processing. **[std]**

Structural parallel inside the framework: phi and sqrt(2) are both
extremal quadratic irrationals — phi maximizes non-closure (hardest to
rationally approximate), sqrt(2) maximizes nonlocality (hardest to
classically reproduce). Same kind of object: the largest departure a
consistency constraint allows.

---

## Ledger — what's standard vs new

| claimed phenomenon | status | where |
|---|---|---|
| Eddington factor-2 | std, reproduced 2.04 | v7 |
| Shapiro delay curve | std, reproduced | v8A |
| quadrupole 2w radiation | std, reproduced | v8B |
| capture cross-section 3 sqrt(3) M | std, reproduced to 0.7% | v12 |
| Hawking M^-2 / M^3 linear | std, reproduced | v13 |
| Malus cos^2(d/2), Tsirelson 2 sqrt(2) | std, reproduced | v16–v17 |
| branch cut -> KK charge healing | new framing | v3 |
| recurrence dw = phi^2 | new | v2 |
| no-horizon-from-smooth-bump | new (toy theorem) | v8C |
| 1-D fiber = classical (3 proofs) | new synthesis | v14–v16 |
| Fibonacci charge no-go | new | v18 |
| golden coupling ladder as phi's home | new | v3, v18 |

---

## Open problems

1. ~~Dynamical bundle.~~ **Done — T17**: wave dynamics on base x S^1
   with a golden potential excites only Fibonacci modes; KK mass tower
   modulates the ladder. (Full S^3 dynamics still open.)
2. ~~Phyllotaxis microstates.~~ **Done — T13**: golden cells are
   area-fair; Fibonacci cell counts give a golden staircase hugging
   A/4 with worst-case undershoot 1/phi.
3. ~~Binary merger.~~ **Done — T14**: inspiral chirp -> merger ->
   ringdown reproduced; quadrupole `2*omega` radiation throughout.
4. ~~3+1 ADM.~~ **Done — T18**: conformally flat is exact in 2+1D;
   nonlinear Hamiltonian constraint with self-determined Lambda;
   Raychaudhuri focusing blow-up reproduced. (Full BSSN/shift/lapse
   slicing conditions remain open.)
5. ~~Running coupling / ladder origin.~~ **Done — T15/T16**: the
   ladder is the Perron eigenvalue of the golden-mean-shift transfer
   matrix; ln phi = 0.4812 is simultaneously the coupling slope and
   the topological entropy per site.
6. ~~Spherical-sector microstates (string-net).~~ **Done — T30/T31**:
   raw admissible labelings carry ~1.1 nats/cell of LOCAL constraint
   entropy (gauge volume), while the F-move quotient on punctured
   patches counts exactly F_{B-1} fusion channels — slope ln phi,
   intercept -2 ln D — the TEE constant derived from the lattice.
7. ~~N = F_k mechanism~~ **Done — T34/T35/T36**: extremal principle
   (PhiRes records = F_k), dynamical rule (record-latched
   birth-death; Q = N·dist floor 1/sqrt5 vs 1.75 gap never
   closes), and microscopic mechanism (seam localization on the
   Fibonacci-quasicrystal ring — coherent edge iff N = F_k).
8. ~~T*M prefactor~~ **Done — T33**: the 12% is a secant-vs-endpoint
   artifact.  T_k is the rung secant; quoting it at endpoint M_k
   gives 1.12 x Hawking, at M_{k-1} gives 0.88, at midpoint
   conventions ~1.000, and at the mean-value mass M* = 0.893 M_k
   exactly 1/(8 pi).  Residual ~0.7% = real discreteness correction.
