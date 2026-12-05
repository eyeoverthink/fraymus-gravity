# Fraymus Gravity

Fraymus Gravity is a collection of Python experiments and a monograph on
harmonic fields, reduced gravity models, and Fibonacci fusion counting.
Each example runs as a standalone module and writes plots or animations.

The shared solver handles periodic grids. The Schwarzschild ray tracer
uses a prescribed exterior metric. The boundary experiments count
vacuum fusion channels and study models built from those counts.

## Run locally

From the repository root, with Python 3.12 (the verified environment):

```sh
python -m pip install -r requirements.txt
python -m unittest discover -s tests -v
python -c "from pathlib import Path; Path('outputs').mkdir(exist_ok=True)"
python -m examples.v12_schwarzschild
python -m examples.v42_pagecurve
python -m examples.v43_evaporation
python -m examples.v44_dwell
python -m examples.v44_dwell --edge-preparation
python -m examples.v45_resize
python -m examples.v46_reservoir
python -m examples.v47_collective
python -m examples.v48_phased_bath
python -m examples.v49_linewidth
python -m examples.v49_linewidth --detuning-scan
python -m examples.v50_elastic_ring
python -m examples.v51_relaxed_ring
python -m examples.v52_growth_front
python -m examples.v53_live_geometry
python -m examples.v54_site_loss
python -m examples.v55_trap_trace
python -m examples.v55_fixed_time
python -m examples.v56_bounded_hopping
python -m examples.v57_timed_relaxation
python -m examples.v58_finite_thermalization
python -m examples.v59_reset_sweep
python -m examples.v60_wide_windows
```

Set Matplotlib's `MPLBACKEND` environment variable to `Agg` on a headless
machine. Examples reuse fixed filenames under `outputs/`. To preserve
archived renders, run from a fresh directory with its own `outputs/`
and the repository root on `PYTHONPATH`.

## Verified baseline

| Experiment | What the current implementation checks |
| --- | --- |
| `v3_quantized`, `v4_poisson` | Curvature uses the unmixed second derivatives. On the torus the Poisson solve removes the mean density and sets the mean potential to zero. Gaussian density wraps with the box period when supplied. |
| `v5_dynamics`, `v6_jeans` | The particle experiments step through periodic fields and save complete snapshots before drawing. Repeating or reordering a frame leaves the integration unchanged. |
| `v12_schwarzschild` | The launch correction uses each ray's actual starting radius. A refined bracket at infinity contains the analytic critical impact parameter `3 sqrt(3) M` at time steps 0.03 and 0.015. |
| `v26_tee`, `v27_golden_thermo`, `v30_ensemble`, `v31_remnant` | The vacuum count uses `F_(N-1)` for `N >= 2`. The large-`N` intercept is `-2 ln D`, with `D^2 = phi + 2`. The mass ladder uses the area calibration `A_cell = 4 ln phi`. |
| `v37_holography`, `v38_tm_prefactor` | The cut-sector weights approach `d_a^2/D^2` when both arcs grow. The `1/(8 pi)` secant product for the smooth entropy holds at the arithmetic mean mass. |
| `v42_pagecurve` | At initial rung `K=20`, the exact counts give envelope values of **38.212%** and **38.172%** of the initial entropy at the two rungs near turnover. They approach `1/phi^2` as the initial rung grows. The two-cell remnant has one vacuum state and exactly zero remaining entropy. |
| `v43_evaporation` | Three coherent, charge-neutral radiation modes supply the missing capacity. All 6,765 vacuum basis paths at 21 initial anyons preserve charge and decode from radiation. A rank-3 entangled reference recovers with unit fidelity to numerical precision. The Haar mean peaks at **39.193%** at 21 anyons and **38.197%** at 46,368 anyons on the prescribed ladder. |
| `v44_dwell` | All sizes in four windows evolve under the same growth and local-loss rules. None of the four Fibonacci centers passed the predeclared 5% dwell advantage at either time step. The exploratory band-edge preparation also missed the threshold. |
| `v45_resize` | Births and deletions carry the conditioned wavefunction into the next size. All six golden-angle dwell-ratio estimates are below parity with the slower immediate neighbor. No window clears the 5% criterion. The 233-site dwell estimate at step 0.4 is 0.835 times the slower neighbor, with a 95% interval of 0.694–0.988. |
| `v46_reservoir` | A local insertion-bond interaction gives growth and loss rates through reservoir spectral weights and Fermi factors. The one-bath calculation recovers grand canonical equilibrium. The driven two-bath model misses the Fibonacci selection criterion at both widths, including the energy-resolved check without forced thermalization. |
| `v47_collective` | A common reservoir couples coherently to every old site at the same total strength as v46. Under the same controls, neither the coherent coupling nor the site-resolved control yields a Fibonacci occupancy or dwell peak. The coherent stationary mode follows the upper boundary when the 233-site window is widened. |
| `v48_phased_bath` | Fixed spatial windings of one and two turns redistribute the coherent transition weights. Neither winding produces a Fibonacci occupancy or dwell peak at either reservoir width, with the v46 controls held fixed. |
| `v49_linewidth` | Five narrower widths and two fixed detuning controls give 0/25 complete settings passing. A separate 25-point common-detuning scan finds dominant resolved lines in 14 golden target cases. None of those cases passes both local criteria, and no shared offset selects all three target sizes. |
| `v50_elastic_ring` | A nearest-neighbor spring favors the rotation's convergent sizes in equilibrium over sizes 32–420. The thermalized driven sweep misses the joint criterion. At stiffness 0.4 and half-width 0.36, the state-by-state follow-up clears it at 89, 233, and 377 in five- and nine-size windows. Both geometry controls miss it. |
| `v51_relaxed_ring` | The free ring relaxes to equal spacing and loses the Fibonacci peaks. Anchors as stiff as the bond springs retain all six golden equilibrium peaks. The driven state-by-state check passes at 89, 233, and 377 at anchor-to-spring ratio 100 and half-width 0.36, and in the rigid baseline. The 17-size thermalized sweep misses the joint criterion. |
| `v52_growth_front` | Repulsive deposition generates a stable 139.679-degree divergence in one branch without site anchors. No autonomous setting gives more than one Fibonacci equilibrium peak across sizes 32–420. No driven setting favors all three tested Fibonacci sizes by the joint criterion. A local peak survives at 377 in the nine-size check. |
| `v53_live_geometry` | Carrying geometry through growth and loss makes the 377-site dwell advantage depend on the order of the jumps. After four return cycles at half-width 0.36, the running front gives dwell ratios of 0.888 for growth first and 1.070 for loss first, compared with 1.416 on the frozen chain. Short paired walks also spend less time at 377 on average. |
| `v54_site_loss` | The bath gives each possible deleted site a different loss rate. Over the last 64 of 128 jumps, the all-site model spends more time at 377 than either baseline at both widths. Rare, long waits at neighboring sizes dominate the mean dwell, and the joint 5% peak criterion is missed. |
| `v55_trap_trace`, `v55_fixed_time` | In the two replayed long waits, a birth creates a very short bond and a deep ground state. Reservoir occupation suppresses escape from that state. Over a common time horizon the primary all-site model misses the joint 5% peak criterion at both widths. |
| `v56_bounded_hopping` | Normalized exponential hopping caps each bond and reduces the two replayed mean waits to 184 and 128. The primary fixed-time comparisons still miss the joint criterion at 377 under both bath widths. |
| `v57_timed_relaxation` | Continuous spring motion during bath waits reduces elastic energy. At half-width 0.36 the primary all-site model has a late 377 occupancy ratio of 1.062 and a restricted dwell ratio of 0.954. No late comparison clears the joint 5% threshold. |
| `v58_finite_thermalization` | State-carried excitation populations give a late point pass at 377 for the narrow bath with no internal resets. Both intervals cross the threshold, and control groups also give isolated passes. A mean reset time of 1,000 gives no late primary pass. |
| `v59_reset_sweep` | With 32 fresh seeds per condition, the original narrow-bath, no-reset peak fails to reproduce. Its late occupancy and restricted dwell ratios are 0.699 and 1.064. None of the five reset rates passes the joint threshold at either width on the primary front. |
| `v60_wide_windows` | The same balanced sweep in 33-size windows with off-center starts yields no shared peak at 89, 233, and 377. One 89-site result clears the point cutoff from both sides with a wide interval. No primary condition gives a 377-site point peak. |

The vacuum entropy here is the log of a Hilbert-space dimension. The
`v42` curve uses the prescribed envelope `min(transferred, remaining)`
on an assumed ladder. `v43` builds a radiation state in a
charge-preserving path-register model and evaluates the ordinary
reduced-state entropy with the cut charge retained. Its terminal
encoder assumes access to three orthogonal wave packets. The near-half
cut of the same vacuum Hilbert space approaches 50%, so the 38.2%
limit depends on the prescribed Fibonacci sampling schedule.

See the [v43 model and benchmark](THEORY.md#v43-charge-preserving-evaporation)
for the local encoding rule, recovery checks, and entropy convention.
The [v44 dwell test](THEORY.md#v44-open-ring-dwell-test) records the
protocol, controls, and negative result. Its measured rates do not
support replacing the prescribed v43 ladder with this dynamics.
The [v45 carry test](THEORY.md#v45-state-through-size-changes) compares
state-preserving jumps with an exact reset calculation under the
same bath. It records the conditioned deletion rule, uncertainty,
and the difference between relative selection and absolute dwell.
The [v46 reservoir test](THEORY.md#v46-reservoir-derived-size-transitions)
specifies a weak-coupling interaction and derives both directions of
each size transition. Its steady state favors the lower boundaries
of the driven windows. Its results apply to the tested contact
operator and reservoirs.
The [v47 collective test](THEORY.md#v47-collective-insertion-coupling)
keeps those reservoirs and changes the spatial coupling. At the
233-to-234 link, coherence narrows the RMS internal energy mismatch
to 0.0358, compared with 0.4925 for the local bond and 0.4112 for
the site-resolved control. None of these couplings establishes the
Fibonacci ladder.
The [v48 phase test](THEORY.md#v48-spatial-phase-in-the-collective-bath)
holds the bath and geometry protocol fixed and changes the phase
across the old sites. At the 233-to-234 link, one winding
redistributes about 64% of the normalized squared-amplitude weight
between energy-state pairs. The 233-site occupancy ratio changes
from 0.988463 to 0.988459 at the narrow width.
The [v49 linewidth test](THEORY.md#v49-linewidth-and-transition-resolution)
distinguishes a dominant, isolated transition from a narrow band
fed mostly by Lorentzian tails. The size-blind detuning scan
finds off-target peaks and occasional target peaks, with no
shared setting favoring all three Fibonacci sizes.
The [v50 spring model](THEORY.md#v50-elastic-free-energy-of-rotation-rings)
uses the same nearest-neighbor spring at every size. In equilibrium,
the golden and alternate rotations peak at their own continued-fraction
denominators. The mechanism assumes a constrained rotation and a
circumference proportional to the number of sites.
The [v51 relaxation test](THEORY.md#v51-finite-anchoring-and-elastic-relaxation)
lets sites move against finite anchors, recomputes the hopping and bath
phase from the relaxed positions, and checks the released and rigid
limits against the same selection protocol.
The [v52 growth-front test](THEORY.md#v52-repulsive-growth-front-with-free-ring-relaxation)
generates deposition angles from repulsion and lets the ring's springs
move every site between births. It tracks the angle the front generates
and tests the size preference of the resulting ring snapshots separately.
The [v53 geometry-memory test](THEORY.md#v53-carry-the-geometry-through-growth-and-loss)
carries the surviving coordinates through births and deletions. It tests
matched return cycles and compares finite bath-driven trajectories with
the frozen v52 chain.
The [v54 site-loss test](THEORY.md#v54-site-resolved-bath-loss-on-long-walks)
uses the bath spectrum to assign a loss rate to each candidate site.
It compares 128-jump walks with those using the newest-site rule and
the frozen size chain. Use `--workers` to run independent walks in
parallel.
The [v55 replay and fixed-time test](THEORY.md#v55-trap-replay-and-fixed-time-walks)
checks the v54 long waits directly, then compares new walks on the same
elapsed-time interval. The replay reads `outputs/fraymus_v54_site_loss.json`
by default. Use `--v54-data` to point it at an archived run.
The [v56 bounded-hopping test](THEORY.md#v56-bounded-gap-hopping)
replays the same traps with exponential gap hopping. It keeps the
mean hopping and repeats the elapsed-time comparison with v55's
controls. The CLI accepts `replay` or `fixed-time` to run just one
part of the experiment.
The [v57 between-jump relaxation test](THEORY.md#v57-spring-relaxation-during-bath-waits)
allows the springs to relax during the time between bath events.
It reads `outputs/fraymus_v56_fixed_time.json` for the frozen
control. Use `--v56-data` to point it at an archived comparison.
The [v58 finite thermalization test](THEORY.md#v58-finite-internal-thermalization)
carries an excitation through each resize. It compares no internal
resets with a finite canonical reset clock and uses the archived v56
walks as the instantaneous-thermalization comparison. The same
`--v56-data` option selects the archive.
The [v59 balanced reset sweep](THEORY.md#v59-reset-rate-sweep-with-balanced-controls)
uses 32 fresh seeds per geometry and condition. It sweeps five
reset rates with all-site loss and checks the two endpoints with
newest-site loss. The runner writes the paths incrementally.
The [v60 wide-window test](THEORY.md#v60-wider-windows-with-off-center-starts)
repeats the balanced sweep around 89, 233, and 377. It starts
half the paths below each center and half above, and counts
which target and off-target comparisons have enough observations.

## Research directions

- **Ladder selection.** The resonance records are Fibonacci counts.
  `v40` assumes these states in the latched chain, and `v41` measures
  eigenmode participation on a closed ring. `v44` tests one local bath
  model over all counts in each window. `v45` retains the state
  across jumps and still finds no robust selection. `v46` tests one
  explicit insertion-bond coupling with energy-resolved reservoir
  rates; `v47` tests an equal-phase full-ring coupling at matched
  strength. `v48` tests two fixed spatial windings, and `v49`
  resolves individual transition lines without finding robust
  selection. `v50` finds equilibrium and driven selection with
  an imposed elastic constraint. `v51` shows that the driven
  result survives strong finite anchors. `v52` finds a near-golden
  angle in anchor-free growth and misses the joint size criterion.
  `v53` shows that the isolated 377-site peak depends on the resize
  history. `v54` finds elevated occupancy at 377 with site-specific
  loss and a mean dwell comparison sensitive to long waits.
  `v55` traces the long waits to short-bond hopping and bath
  occupation and misses the fixed-time peak criterion.
  `v56` removes the two replayed stalls with bounded hopping
  and finds no joint peak in the primary fixed-time runs. `v57`
  adds spring motion during the waits and also misses the late
  joint threshold. `v58` finds a narrow-bath point pass when
  excitation states carry through resizes without internal resets,
  with broad uncertainty and isolated passes in controls. `v59`
  does not reproduce the peak in a larger balanced sweep. `v60`
  finds no shared peak in wider windows started away from the
  three target sizes.
  Dynamical selection during evaporation remains open.
- **Geometry and entropy.** The exact boundary count follows from
  Fibonacci fusion. An independent map from geometric area to the
  boundary Hilbert space would test the physical area law.
- **Benchmarks and assumptions.** The Schwarzschild experiment validates
  the ray tracer for the specified metric. The reduced gravity and
  thermodynamic examples each state the equations they impose.

## Repository map

- [fraymus/](fraymus/) contains the shared field, periodic numerical, and exact counting routines.
- [examples/](examples/) contains the versioned experiments and visualizations.
- [tests/](tests/) contains numerical regressions, exact entropy checks, and charge and recovery tests.
- [THEORY.md](THEORY.md) and [PAPER.html](PAPER.html) describe the research arc and preserve its negative results.
