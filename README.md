# fraymus-gravity

Golden-ratio (φ) harmonic field models for toy gravity experiments —
from a 5D "harmonic correction" function to a calibrated relativistic
ray-tracer and an audited microstate theory, with an honest ledger of
what's standard physics vs what's derived inside the framework.

**See [`THEORY.md`](THEORY.md)** for the formal write-up: axioms, twelve
numbered theorems with verification status, and open problems.

The central idea: φ plays three distinct roles —

| role | where | effect |
|---|---|---|
| **frequency** | `sin(x·φ)` | spatial tiling density |
| **phase** | `sin(x + φ)` | translation; φ ≈ 92.7°, just past quadrature |
| **angular step** | `2π/φ² ≈ 137.5°` | golden angle → phyllotaxis, quasicrystals |

## The arc (v1 → v18)

Harmonic toy → compact dimension → sourced geometry → dynamical matter →
calibrated relativity → horizon → entropy audit → quantum boundary.

| ver | result |
|---|---|
| v1 | 5D harmonic field — decorative constants |
| v2 | compact `w`, Fibonacci spectrum; branch cut discovered; recurrence `Δw = φ²` |
| v3 | KK charge quantization heals the cut; `K = −e^{−2u}∇²u` on the slice |
| v4 | `∇²u = κρ` — geometry solved; Gauss–Bonnet `∫K e^{2u}dA ≈ 0` |
| v5 | closed matter↔geometry loop; Keplerian shear + collapse |
| v6 | Jeans instability; `P(k)` growth from noise alone |
| v7 | null geodesics via `n = e^{2u}`; Eddington ratio **2.04** |
| v8 | Shapiro delay + quadrupole `2ω` ripples + **no-horizon theorem** (0/40) |
| v9 | lapse collapse `f = 1−2u` → true horizon; 43/44 rays captured |
| v10 | accretion disk; frozen-infall shell at `r_h` |
| v11 | infalling sky: escape cone `θ_c(r)` → fully dark inside ~5 `r_h` |
| v12 | calibrated isotropic Schwarzschild: `b_crit = 5.230M` vs `5.196M` (**1.007**) |
| v13 | full lifecycle: `r_h` grows by accretion, dies by `dM/dt ∝ −M⁻²` (`M³` linear, R²=0.95) |
| v14 | entropy audit: Fibonacci windings give `S ~ ln A`, not `A/4` |
| v15 | combinatorial ladder: compositions reach `S ~ √A` — the 1-D ceiling |
| v16 | Tsirelson: fiber correlator is classical (CHSH ≤ 2); quantum `−cos δ` → **2.828** |
| v17 | Hopf promotion: complex fiber over `S²` → `cos²(δ/2)`, CHSH → 2.825, `S ~ A` allowed |
| v18 | **no-go**: Fibonacci charge selection impossible (Zeckendorf closure → ℤ); φ belongs in couplings |
| v19 | phyllotaxis microstates: golden cells are area-fair → `S ~ A` holds; Fibonacci cell counts → staircase hugging `A/4`, undershoot `1/φ` |
| v20 | binary merger: Peters `a⁴` inspiral → quadrupole chirp (rms ↑3×) → merger → damped ringdown |
| v21 | the ladder IS the entropy: hard-core lattice gas counted by `F_{N+2}` (rings → Lucas numbers); `S/site → ln φ` = coupling slope; φ = Perron eigenvalue of `T` |
| v22 | dynamical fiber: `Ψ` on base×S¹ with golden potential `Σφ⁻ⁿcos(Fₙw)` — **100% of excited-mode power lands on Fibonacci k**; ladder emerges, steepened by KK mass `1/k²` |
| v23 | **3+1 ADM**: nonlinear Hamiltonian constraint `∇²u = −e^{2u}(8πρ+K²/4−Λ)` (exact in 2+1D); Λ self-determined by closed universe; K executes real Riccati blow-up → trapped-region freeze |
| v24 | collapse of the lapse: 1+log-type slicing `α_t = α²K` → α dips to 0.03 at collapse sites, freezing them dynamically — the internal frozen-star mechanism |
| v25 | Fibonacci anyons: `τ×τ = 1+τ` makes `N_τ` = the v21 transfer matrix; fusion dims `= Fₙ`, `d_τ = φ`, topological entropy `ln φ`; golden F-symbols + pentagon R-phases; braid orbit dense → universal gates |
| v26 | Golden TEE correction: τ-anyon per cell → `S = ln F_{N−1}`; constant later identified as `−2 ln D` via `φ√5=φ+2=D²` (v34); Fibonacci TEE `−ln D = −0.643` per boundary; predicts `S = A/4 − n_c ln D` and cell area `4 ln φ = 1.925 l_p²` |
| v27 | Golden thermodynamics: mass ladder `M_k = √(F_k·lnφ/4π)`, ratio → `√φ`; evaporation in bursts of `21.4%` of mass (`1−1/√φ`); burst temperature recovers `T·M → 0.045 = 1.12×` Hawking — `T~1/M` emerges; **zero `ln A` correction** vs LQG's `−3/2` |
| v28 | Modular data identified: `S=(1/D)[[1,φ],[φ,−1]]`, `S²=I`, `(ST)³=e^{i7π/10}I` → **`c = 14/5 mod 8`** — the category is `(G2)₁`, an exceptional-group WZW; φ = q-dim of G2's 7-dim fundamental; horizon edge → thermal Hall `κ = (14/5)κ₀T` |
| v29 | **Adversarial audit**: Fibonacci-N quantization is conjecture — uniformity scan of all N∈[180,1200] shows no Fibonacci advantage (percentiles 9–86). Core law `S=A/4−ln√5`, `A_cell=4lnφ`, c=14/5 survive unconditionally; mass ladder/bursts downgraded to conditional |
| v30 | No canonical ensemble exists: `Z(β)=ΣF_{N−1}e^{−βM_N}` diverges ∀β (convex summand — the real-BH negative-heat-capacity pathology reproduced); boxed ensemble pins to ~2-state boundary layer with `O(1)` offset `= lnφ²` exactly; microcanonical forced → `ln A` coeff = 0 **stands** |
| v31 | Golden remnant: cascade terminates at `N=2` → `Ω=F₁=1`, `S=0` (N=1 impossible, `F₀=0`; τ self-dual so `τ×τ→1` allowed); `M_rem=0.277` = 18% of mass; radiated entropy totals S₀ exactly; golden Page curve turns over mid-cascade |
| v32 | Cloak ↔ hole dictionary: Pendry blow-up rays `F(straight virtual rays)` hug cavity + exit unshifted (golden-power map cloaks too — any monotone map); `detJ→0` ↔ lapse `α→0`, cavity ↔ horizon — the BH is a cloak run to its singular limit (capture, not guidance) |
| v33 | **Coherence audit**: golden F-matrix passes pentagon on all 50 channel-tuples (dev 1e-16); hexagon scan on the phase torus **derives** `R^{ττ}_1=e^{4πi/5}`, `R^{ττ}_τ=e^{−3πi/5}` uniquely — pentagon phases are consistency outputs; category fully verified (S,T,F,R) |
| v34 | Lucas sector: closed-edge horizon counts `tr(T^N)=L_N` → `S=A/4+(−1)^Nφ^{−2N}` no constant; identity `φ√5=φ+2=D²` recasts the open-chain constant as `−2 ln D` = TEE of two boundaries — corrects T21; sphere sector = open string-net problem |
| v35 | **Microscopic test (honest negative)**: Fibonacci string-net on the golden sphere (hull→Delaunay→dual trivalent net, fusion-admissible labelings) → `lnΩ/N ≈ 1.1 nats/cell` = local constraint entropy, **not** `ln φ`; the anyon entropy lives in the F-move quotient (fusion channels), resolving audit point C consistently |
| v36 | **The quotient computed**: punctured disk patches of the real net with B τ-legs → fusion-channel count via tree DP; comb/pairwise/reversed trees give **identical counts = F_{B−1}** on every patch (F-move invariance on the real geometry); slope `0.4811 = ln φ` (anyonic dof per boundary leg, derived) and intercept `−1.285 ≈ −2 ln D` (T21's TEE constant, derived); mixed-boundary labelings match the ordered fusion-matrix product |
| v37 | **Toy holography**: fusion-space entropy is a *pure boundary function* — patches with different interiors but equal B carry identical `S = B ln d_τ − 2 ln D` (RT form: min-cut legs × `ln d_τ`); contiguous-arc entanglement saturates O(1) with sector probabilities `p_a = (d_a/D)² = |S_{0a}|²` — the modular S-matrix IS the vacuum entanglement spectrum |
| v38 | **T·M prefactor resolved**: T22's `T_k = ΔM/ΔS` is a rung *secant*; quoting it at endpoint `M_k` gives 1.120× Hawking, at `M_{k−1}` gives 0.880 (Hawking bracketed), midpoint conventions land ~1.00, and the mean-value mass `M* = 0.893 M_k` gives `1/(8π)` exactly — the 12% gap was an evaluation-point artifact, residual ~0.7% is real discreteness |
| v39 | **Why N = F_k — record-resonance stationarity**: the horizon count is a *record high* of the lattice coherence `ΦRes(N) = 1 − 2·dist(Nφ, ℤ)`; best-approximant theorem gives `ΦRes(N) ≤ ΦRes(F_k)` for all `N < F_{k+1}` (verified to N = 2583), so records = Fibonacci **exactly**; residual `F_k φ − F_{k+1} = (−1)^{k+1} φ^{−k}` — same family as T29/T31; an extremal principle (not yet a dynamics) that upgrades the last open problem |

**`PAPER.html`** — single-file synthesis monograph (reader's edition): axioms, all 31 theorems with std/new/audit/neg ledger, falsifiable-signature table, corrections history, open problems. THEORY.md remains the source of truth.

## Headline numbers

| check | measured | theory |
|---|---|---|
| Eddington deflection factor | 2.04 | 2.00 |
| capture cross-section `b_crit` | 5.230·M | 3√3·M = 5.196 |
| evaporation `dM/dt` exponent | −2.00 | −2 |
| `M³(t)` linearity | R² = 0.95 | 1 |
| CHSH (complex fiber) | 2.825 | 2√2 = 2.828 |
| Gauss–Bonnet `∫K dA` | −0.0001 | 0 |

## Theorem highlights (details in THEORY.md)

- **T5**: a smooth conformal bump scatters but cannot trap — horizons need `g₀₀ → 0`
- **T9**: a 1-D real fiber is a classical hidden variable (proved 3 ways)
- **T10**: complex fiber over `S²` ⇒ qubit geometry; `2√2` and `A/4` reachable
- **T11/T12**: charges must be all of ℤ; φ is a *coupling*, not a quantum number

## Layout

```
fraymus/model.py     # PHI, ALPHA, FIB, v1–v3 fields, Poisson, curvature
examples/            # slices_5d, animate_t, coupled_sweep, phase_test,
                     # spiral, lissajous, v2_evolved … v18_fibonacci_closure
outputs/             # generated PNGs / GIFs / MP4s + video_transcript.txt
THEORY.md            # axioms, theorems, ledger, open problems
```

## Usage

```bash
pip install -r requirements.txt
python -m examples.v13_lifecycle    # from repo root
```

Scripts save to `outputs/` (use `MPLBACKEND=Agg` headless).
GIFs → MP4: `ffmpeg -i in.gif -pix_fmt yuv420p out.mp4`.

## Honest caveats

- Newtonian-limit gravity on a torus for v4–v6; toy lapse for v9–v11;
  calibrated isotropic Schwarzschild only for v12–v13.
- "Quantum gravity" language is aspirational — the machinery (compact
  dimensions, charge quantization, Gauss–Bonnet, geodesics, Hopf bundle)
  is real; the ontological claim is not.
