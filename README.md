# fraymus-gravity

A toy quantum-gravity monograph built end-to-end from one constant,
**ln φ = 0.4812**: 39 runnable experiments, 34 numbered theorems, and an
honest ledger separating standard physics, framework-derived results,
conditional claims, and honest negatives.

Starts from a 5D "harmonic correction" field and ends with a lattice
microstate theory where the Bekenstein–Hawking constant, the topological
entanglement term, an RT-type area law, and the Hawking `T·M` product
are **derived, not posited** — on a phyllotactic net sampled at the
golden angle.

**Reader's edition:** [`PAPER.html`](PAPER.html) — single-file synthesis
(dark/gold, sticky nav, all theorems, falsifiable table, corrections
history). **Source of truth:** [`THEORY.md`](THEORY.md).

## The result chain

```
ΦRes(N) record highs          coherence extremality — best approximants of φ
      │                              ── T34 (v39)
      ▼
  N = F_k  →  fusion channels on punctured net  =  F_{B−1}   ── T31 (v36)
      │        (F-move invariant across tree shapes)
      ▼
  S = B·ln d_τ − 2 ln D        pure boundary function        ── T21/T32
      │        = RT form: min-cut legs × ln d_τ − TEE         (v37)
      ▼
  mass ladder M_k ∝ √F_k  →  21.4% bursts  →  T·M → 1/(8π)   ── T22/T33
      │        (midpoint convention; secant artifact resolved)
      ▼
  modular data (S,T,F,R) → c = 14/5 → category = (G2)₁        ── T23/T27
```

One mechanism — φ-extremality — runs through every layer: the same
`ΦRes` primitive that selects `N = F_k` has residual
`F_k φ − F_{k+1} = (−1)^{k+1} φ^{−k}`, the same family as the ring
residual `±φ^{−2N}` and the Binet detuning of the fusion count.

## The process

The monograph was built as a sequence of **posit → simulate → audit →
correct** passes, with the audit passes taken as seriously as the
construction passes:

| stage | what happened | outcome |
|---|---|---|
| construct | harmonic field → compact fiber → sourced geometry → geodesics → horizon (v1–v13) | calibrated relativity toy; `b_crit` to 0.7% |
| first entropy | Fibonacci windings count `S ~ ln A` — FAILS the area law (v14–v15) | honest negative; sent back |
| combinatorics | hard-core lattice gas ⇒ `F_{N+2}`; entropy/site `= ln φ` = coupling slope (v21) | entropy IS the ladder — T15 |
| category | `τ×τ = 1+τ` Fibonacci anyons; pentagon + hexagon verified; `c = 14/5` ⇒ `(G2)₁` (v25, v28, v33) | full (S,T,F,R) data derived |
| **audit #1** | golden angle makes ALL N fair — `N = F_k` is not selected by uniformity (v29) | ladder demoted to CONDITIONAL — T24 |
| ensemble | no canonical ensemble exists (convex summand = negative-heat-capacity pathology); microcanonical forced (v30) | zero `ln A` coefficient stands |
| **audit #2** | real string-net on the golden sphere: raw labelings give `1.1 nats/cell`, NOT `ln φ` (v35) | honest negative; located the right object |
| quotient | punctured-disk fusion channels `= F_{B−1}` exactly; TEE `−2 ln D` derived (v36) | T31 — the credibility upgrade |
| holography | entropy is a pure boundary function; `|S_{0a}|²` = entanglement spectrum (v37) | RT-type law — T32 |
| bookkeeping | T·M 12% gap = secant-vs-endpoint artifact; midpoint → `1/(8π)` to 0.7% (v38) | open problem closed — T33 |
| selection | `ΦRes` record highs sit **exactly** on `N = F_k` (best-approximant theorem) (v39) | conditional → stationarity rule — T34 |

The pattern worth keeping: **every audit that "failed" located the right
object.** v14's negative led to T15; v29's demotion led to T34; v35's
negative led to T31.

## The arc (v1 → v39)

Harmonic toy → compact dimension → sourced geometry → dynamical matter →
calibrated relativity → horizon → entropy audit → quantum boundary →
derived microstate theory.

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
| v40 | **The dynamics — record-latched birth-death**: naive ΦRes-gating FAILS (honest negative — semiconvergent traps outnumber records 20:1 with vanishing deficits; fib-share saturates <1); the fix is the *resolution-normalized* landscape `Q(N) = N·dist(Nφ,ℤ)` — Fibonacci pins to the Markov floor `1/√5`, every non-Fibonacci ≥ 1.75 (**hard gap, never decays**); record-latched dynamics dwells only on rungs and descends `F_{k+1} → F_k → … → F_3` — the S=0 remnant |
| v41 | **The decoherence mechanism — derived**: the closed edge is a Fibonacci quasicrystal — three-gap theorem gives exactly 2 gap sizes at `N = F_k` (perfect approximant) vs 3 at other N (a seam defect); tight-binding ring shows mean participation **locally maximal at every F_k (7/7)**, band-edge mode spans `~0.8N` at records vs `~3 sites` at traps, and off-record rings carry 4.6 vs 1.8 seam-localized states — off-record edge modes drain each winding; the T35 latching is now computed, not assumed |
| v42 | **The golden Page curve — quantized peak**: rung cascade emits one quantum `e_k = F_{k−2}·lnφ` per burst (first burst = `1/φ²` = 38% of S₀, front-loaded); `E = min(R,S)` turns over at `F_k = F_K/2` — but the ladder jumps past it: both straddling rungs give `E = S_0/φ²` (golden identity `1−φ^{−1}=φ^{−2}`), so **the Page peak is quantized at 38.2%, flat over two rungs** — the continuum `S_0/2` is unreachable; E → 0 exactly at the `Ω=1` remnant |

## Headline numbers

| check | measured | theory |
|---|---|---|
| Eddington deflection factor | 2.04 | 2.00 |
| capture cross-section `b_crit` | 5.230·M | 3√3·M = 5.196 |
| evaporation `dM/dt` exponent | −2.00 | −2 |
| CHSH (complex fiber) | 2.825 | 2√2 = 2.828 |
| T·M product (midpoint) | 0.0401 | 1/(8π) = 0.0398 |
| entropy slope per leg | 0.4811 | ln φ = 0.4812 |
| TEE intercept | −1.285 | −2 ln D = −1.2859 |

## Falsifiable signatures

Numbers the framework commits to, where it differs from standard counts:

| signature | value | vs |
|---|---|---|
| entropy constant per golden cell / leg | `ln φ = 0.4812` | `ln 2` (bits) |
| coefficient of `ln A` correction | **0 (exact)** | `−3/2` (LQG/Cardy) |
| cell area | `4 ln φ = 1.925 l_p²` | `4 ln 2 = 2.77 l_p²` |
| TEE per boundary | `−ln D = −0.6428` | model-dependent |
| burst fraction | `1 − φ^{−1/2} ≈ 21.4%` | continuum Hawking flux |
| edge central charge | `c = 14/5` → `κ = (14/5)κ₀T` | `(G2)₁` / FQH ν=12/5 |
| residual oscillation | `±φ^{−2N}`, alternating | smooth corrections |

## Implications

- **The Fibonacci category already exists in a laboratory.** The
  fractional quantum Hall state at `ν = 12/5` (Read–Rezayi `k=3`) hosts
  exactly Fibonacci anyons with edge `c = 14/5`. If the horizon edge is
  this category, the toy's edge data are measurable quantities, not
  metaphors — the falsifiable row is an experimental target, not a
  consistency check.
- **`ln φ` vs `ln 2`** is a sharp discriminator: any microstate count
  (lattice, holographic, or thermodynamic) that returns entropy per
  degree of freedom distinguishes golden counting from bit counting.
- **Zero `ln A` coefficient** survives every audit (v29, v30): the
  `±φ^{−2N}` residual decays exponentially with alternating sign.
  A ln-correction measurement on any sufficiently fine count falsifies
  or supports it.
- **Holography as counting theorem**: T32's area law + entanglement
  spectrum `|S_{0a}|²` is a compact model where RT emerges from fusion
  combinatorics alone — useful as a testbed for entropy-first
  approaches to quantum gravity.

## Practicality — honest scope

- **What it is**: a self-consistent toy microstate theory + calibrated
  relativity demos, where every constant in the entropy chain is either
  standard or *derived in-repo*. Every claim is a runnable script.
- **What it isn't**: not a theory of quantum gravity. `N = F_k` is an
  extremal principle, not yet a dynamics; no full BSSN slicing; no
  S-matrix scattering; the staircase's `1/φ` undershoot is a real
  structural gap.
- **What it's good for**: a testbed for microstate-counting methods;
  a worked example of honest-ledger methodology (tagged theorems,
  recorded corrections); an educational ray-tracer; a compact set of
  numbers (table above) that outside microstate counts could be checked
  against.

## Next steps

1. **Close the dynamics gap**: T34 is an extremal principle — build the
   relaxation rule (e.g. ΦRes-gradient coarsening on the net) and verify
   it lands on `F_k`. That would convert the last conditional into a
   derivation.
2. **Full Page curve**: v31 computed the remnant; track radiation-vs-
   remnant entropy through the whole burst cascade (fusion-channel
   entanglement from v37 gives the machinery).
3. **Edge interface**: punctured-disk anyon content vs `(G2)₁` edge
   modes — sharpen the ν=12/5 contact.
4. **BSSN/S³**: full slicing conditions and Hopf-S³ fiber dynamics —
   the largest remaining lift.

## Layout

```
fraymus/model.py     # PHI, ALPHA, FIB, v1–v3 fields, Poisson, curvature
examples/            # v1–v39 runnable experiments (each → outputs/*.png)
outputs/             # generated PNGs / GIFs / MP4s
THEORY.md            # axioms, 34 theorems, std/new/cond/neg ledger
PAPER.html           # reader's-edition synthesis monograph
```

## Usage

```bash
pip install -r requirements.txt
python -m examples.v39_record_resonance    # from repo root
```

Scripts save to `outputs/` (use `MPLBACKEND=Agg` headless).
GIFs → MP4: `ffmpeg -i in.gif -pix_fmt yuv420p out.mp4`.

## Honest caveats

- Newtonian-limit gravity on a torus for v4–v6; toy lapse for v9–v11;
  calibrated isotropic Schwarzschild only for v12–v13.
- "Quantum gravity" language is aspirational — the machinery (compact
  dimensions, charge quantization, Gauss–Bonnet, geodesics, Hopf bundle,
  fusion categories) is real; the ontological claim is not.
- Every audit result is kept in the record — including the two that
  forced corrections (v29 demotion, v35 negative) and the bookkeeping
  fix (v38). Read the ledger before the headlines.
