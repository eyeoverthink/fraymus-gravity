# fraymus-gravity

Golden-ratio (φ) harmonic field models for toy quantum-gravity experiments —
from a 5D "harmonic correction" function to a self-consistent
matter↔geometry simulation loop.

See `THEORY.md` for the formal write-up: axioms, twelve numbered theorems
with their verification status, the standard-vs-novel ledger, and open
problems.

The central idea: the golden ratio plays three distinct roles, and the
model explores each:

| role | where | effect |
|---|---|---|
| **frequency** | `sin(x·φ)` | spatial tiling density |
| **phase** | `sin(x + φ)` | pattern translation (φ ≈ 1.618 rad ≈ 92.7°, just past quadrature) |
| **angular step** | `2π/φ² ≈ 137.5°` | golden angle → phyllotaxis spirals, quasicrystals |

## Model evolution

```
v1  F = sin(xφ)cos(yφ) + tanh(z/φ)e^{−t/φ} + sin(wφ)
        — z, t, w only add constants to an x-y slice. Decorative.
v2  w becomes a COMPACT angular dimension driving a Fibonacci spectrum
        Σ φ⁻ⁿ sin(Fₙ·φ·θ + w·α·Fₙ − r/√φ)
        — structure appears, but irrational winding leaves a branch cut.
v3  Kaluza-Klein quantization: integer Fibonacci windings AND w-charges
        Σ φ⁻ⁿ sin(Fₙ·θ + Fₙ·w + n·α − r·φ/√φ)
        — single-valued on the (x,y) × S¹_w bundle; cut healed.
        Golden angle survives legally as inter-mode phase offsets.
v4  F is SOLVED, not prescribed:  ∇²u = κρ  (Newtonian limit)
        55 (=F₉) masses on the golden spiral → ds² = e^{2u}(dx²+dy²),
        K = −e^{−2u}∇²u.  Gauss–Bonnet verified: ∫K dA ≈ 0 on the torus.
v5  Coupled loop: ρ → solve u → force −∇u moves masses → new ρ → …
        Matter tells space how to curve; curved space tells matter how
        to move. Keplerian shear + self-gravitating collapse.
v6  Jeans instability: 3000 particles, uniform + scale-invariant noise
        — structure forms from jitter alone; P(k) growth measured.
v7  Null geodesics: Fermat n = e^{2u}, r̈ = 2∇u − 2(ṙ·∇u)ṙ.
        alpha(b) measured: geodesic/Newtonian ratio = 2.04 — the
        Eddington factor-of-2 (needs g00 as well as g_ij).
v8  Relativity suite:
        A) Shapiro delay Δt(b) = ∫(n−1)dl vs a distant reference ray.
        B) Binary quadrupole Q̈(t) ~ −4ω²Mr_b²cos(2ωt) driving
           Ψ_tt = ∇²Ψ + S — propagating ripples, cos(2ωt) waveform.
           (Source must orbit subluminally: R_b·ω < c.)
        C) Deep well ray capture: 0/40 bound — a smooth conformal bump
           scatters hard (temporary photon-sphere orbits) but forms NO
           event horizon; capture needs g00 → 0 or dissipation.
v9  Horizon formation: separate lapse g00 = -(1-2u). Where u>0.5 the
        lapse goes negative -> a true horizon at r_h~0.53. Light follows
        n = e^u/sqrt(f) -> n diverges at the horizon: rays freeze
        (frozen-star picture). 43/44 rays captured, b_crit/r_h = 14.8
        vs Schwarzschild's 2.6 — real capture, overcaptured coefficient
        (the toy's lapse/spatial factors aren't Schwarzschild-consistent).
v10 Accretion disk: 400 particles on calibrated Keplerian orbits with
        weak dissipation inspiral into the hole; swallowed particles
        pile into a frozen shell just outside r_h — the 'frozen infall'
        view. Cumulative accretion ~ linear to 100%.
v11 Inside view: launch null rays in every direction from r_obs —
        which directions escape? Escape cone theta_c(r) pinches to ZERO
        for r < ~5 r_h: the sky is fully dark, every direction ends in
        the hole (overdeep toy potential traps well outside the formal
        horizon, consistent with v9's inflated cross-section). Window
        reopens cliff-like at ~5 r_h.
v12 CALIBRATED: swap the toy metric for true isotropic Schwarzschild,
        n(r) = (1+M/2r)^3/(1-M/2r), analytic grad ln n.  Measured
        b_crit(infinity) = 5.23M vs textbook 3 sqrt(3) M = 5.196M —
        ratio 1.007, within 0.7%.  (Key subtlety: the conserved
        impact parameter is b_inf = n(r)*r*sin(psi); launch-plane b
        must be corrected by n(9) ~ 1.245.)  The Fermat ray machinery
        was exact all along — earlier coefficients were toy metrics.
v13 Full lifecycle: calibrated metric back in the DYNAMIC loop.
        Disk accretes -> each swallowed particle adds to M -> r_h = M/2
        GROWS in real time (horizon formation is an event, not a preset).
        Then Hawking evaporation dM/dt = -k/M^2 with outgoing flux
        particles. Checks: fitted slope dM/dt ~ M^-2.00 exactly;
        M^3(t) linear with R^2 = 0.95 (residual noise = late-accreting
        stragglers). kappa is calibrated so the lifetime fills the
        movie — the law is Hawking's, the coefficient is ours.
v14 Entropy audit: count the v3 winding modes ON the horizon circle
        (F_n <= C/lambda_P) as microstates.  Verdict: the golden tower
        gives S ~ ln A (binary) or (ln A)^2 (g_n = phi^n degeneracy),
        vs Bekenstein-Hawking S = A/4 — undercounted by e^A.  Even a
        dense integer spectrum only reaches sqrt(A).  Holographic
        scaling needs EXPONENTIALLY many modes per decade: the
        Fibonacci spectrum, sparsest possible, is exactly the wrong
        side of the ledger.  GSL check: S_BH + S_rad stays ~flat in
        evaporation; S_fib + S_rad balloons — the tower can't hold
        the hole's information.
v15 The combinatorial ladder (Zeckendorf loophole, tested): richer
        countings of the same Fibonacci spectrum, exact big-int DP.
        distinct subsets -> S ~ ln A (slope 0.07); unordered partitions
        -> S ~ ln^2 A (0.15); ORDERED compositions (paths on the fiber)
        -> S ~ 0.639*C ~ sqrt(A) — slope 0.500 exactly, exponential in
        C.  The growth rate rho = 0.5276 solves sum rho^{F_n} = 1 — a
        constant set purely by phi.  But sqrt(A) is still a full
        sqrt(A) short of A/4: NO 1-D mode counting reaches holography.
        Area-law entropy requires 2-D-extensive degrees of freedom —
        microstates must tile the surface, not wind around a fiber.
v16 The Tsirelson bound — why everything settles at 2*sqrt(2).  CHSH
        maximization: the w-fiber sign-correlator (sampled, not assumed)
        IS the classical linear E = -(1-2d/pi) -> capped at 2 exactly
        (Bell).  The quantum -cos(d) correlator peaks at 2.828 at
        pi/4 spacing — 4 correlators x sqrt(2)/2 = the square's
        diagonal; operator bound ||B^2|| <= 8 saturated at maximal
        commutators.  2-sqrt(2) = maximal incompatibility consistent
        with unit-vector structure.  Same theorem as v15: a 1-D fiber
        is a classical hidden variable — quantum needs the dimension up.
v17 The Hopf promotion: fiber goes complex.  Spinor field chi on the
        Hopf bundle S^3 -> S^2 (every qubit state IS this bundle; the
        fiber is phase w).  Sampled overlap |<a|b>|^2 = cos^2(d/2)
        (Malus law verified) -> E = -cos d -> CHSH reaches 2.825 vs
        bound 2.828.  Entropy consequence: a fiber over a 2-D base
        CAN tile area — S ~ A/4 is no longer obstructed.  The v14-v16
        wall was dimensionality: real 1-D fiber = classical hidden
        variable; complex fiber over S^2 = qubit geometry.
v18 The no-go: Fibonacci charge selection fails.  Fields of charge
        q1, q2 multiply to charge q1+q2 — the charge set must be an
        additive semigroup.  {F_n} isn't closed (1+3=4 not Fib); its
        additive closure is ALL of Z (Zeckendorf completeness, fills
        120/120 integers in ~3 iterations).  Real Gaunt coefficients
        confirm: Y_3 x Y_3 -> every parity-allowed l3 nonzero,
        including non-Fibonacci 0,4,6 — the algebra refuses gaps.
        => consistent theory forces the full Dirac integer tower.
        phi survives as a COUPLING, not a charge: phi^-a x phi^-b =
        phi^-(a+b) is a closed group (the v3 ladder was already right).
```

## Key results

- **φ-as-phase is real**: probe response vs phase is sinusoidal; φ ≈ 1.618 rad
  sits just past quadrature.
- **φ is the extremal "never-closing" loop**: Lissajous at ratio φ:1 never
  repeats; its near-returns land at Fibonacci times — "closest to closing,
  never closes" (the maximal irrational).
- **Golden angle ⇒ spiral**: irrational angular step produces phyllotaxis;
  rational steps collapse to rays.
- **Compact w ⇒ charge quantization**: single-valuedness forces integer
  windings — the same mechanism that quantizes charge in Kaluza–Klein theory.
- **Defect → vortex core**: healing the branch cut leaves a winding apex at
  the origin; curvature concentrates there like a conical/cosmic-string
  singularity.
- **Recurrence Δw = φ² ≈ 2.618**: the field's quasi-periodic revival period
  in the compact dimension.
- **Coupling ladder**: amplitudes φ⁻ⁿ = e^{−0.4812n} — a geometric tower
  with constant log-spacing ln φ.

## Layout

```
fraymus/
  model.py           # PHI, ALPHA, FIB, fraymus_v1/v2/v3, Poisson solver,
                     # curvature, interpolation — all shared machinery
examples/
  slices_5d.py       # original 5D slices + 17D projections
  animate_t.py       # v1 t-decay
  coupled_sweep.py   # coupled phase model, w sweep
  phase_test.py      # φ-as-phase experiment, 4 panels
  spiral.py          # golden angle: phyllotaxis + quasicrystal rotation
  lissajous.py       # 3:2 closes vs φ:1 never closes
  v2_evolved.py      # compact-w field + recurrence spectrum
  v3_quantized.py    # KK healing + warp-factor curvature + ladder
  v4_poisson.py      # matter sources geometry (Gauss–Bonnet checked)
  v5_dynamics.py     # full matter↔geometry loop
  v6_jeans.py        # structure from noise + P(k) growth
  v7_geodesic.py     # null geodesics, Eddington factor-2
  v8_relativity.py   # Shapiro delay, GW analogue, capture test
  v9_horizon.py      # lapse-collapse horizon, ray capture
  v10_accretion.py   # Keplerian disk, frozen-infall shell
  v11_inside.py      # infalling observer's escape cone
  v12_schwarzschild.py  # calibrated isotropic metric, b_crit
  v13_lifecycle.py   # birth, growth, Hawking death of a hole
  v14_entropy.py     # Fibonacci microstates vs Bekenstein-Hawking
  v15_zeckendorf.py  # combinatorial ladder: subsets→partitions→compositions→tiles
outputs/             # generated PNGs / GIFs / MP4s
```

## Usage

```bash
pip install -r requirements.txt
python -m examples.slices_5d      # from repo root
python -m examples.v5_dynamics
```

Scripts save to `outputs/` (use `MPLBACKEND=Agg` headless).
GIFs convert cleanly to MP4 with `ffmpeg -i in.gif -pix_fmt yuv420p out.mp4`.

## Notes / honest caveats

- v4–v5 are Newtonian-limit gravity on a periodic torus, not GR.
- The `u` potential is static-instantaneous; v5 uses overdamped leapfrog
  with a phenomenological damping term (stand-in for cooling).
- All "quantum gravity" language is aspirational — this is a harmonic
  field + conformal metric toy model, but the machinery (compact
  dimensions, charge quantization, Gauss–Bonnet, Poisson constraint)
  is real.
