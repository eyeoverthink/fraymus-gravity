"""v57: allow the bounded-hopping ring to relax during physical bath waits."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

import numpy as np

from examples.v46_reservoir import TEMPERATURE, WIDTHS, biased_reservoirs
from examples.v51_relaxed_ring import STIFFNESS
from examples.v52_growth_front import PRIMARY, UNIFORM
from examples.v53_live_geometry import ADVANCES, GEOMETRIES, GRID, TIME, WALK_CENTER, WALK_COUNT, WALK_RADIUS, _spectrum
from examples.v54_site_loss import CONTROL_REPLICATES, _growth, _loss
from examples.v55_fixed_time import DWELL_LIMIT, HORIZON, draw_results, summarize_paths
from fraymus.growth_front import deposition_history, grow_rings
from fraymus.live_growth import birth, initialize_ring, loss
from fraymus.reservoir_rates import canonical
from fraymus.ring_dynamics import bounded_gap_hopping
from fraymus.timed_resize import bath_factor_bounds, relax_during_hold, resize_proposal_bounds, sample_timed_jump


MOBILITY = TIME / 100
SEED = 5701


def timed_walk(initial, phases, angle, advance, uniform, width, rng, *, all_sites,
               mobility=MOBILITY, horizon=HORIZON):
    """Evolve coordinates between time-dependent resize proposals."""
    baths = biased_reservoirs(width)
    factors = bath_factor_bounds(baths)
    first, last = WALK_CENTER - WALK_RADIUS, WALK_CENTER + WALK_RADIUS
    state = initial
    clock, proposals = 0.0, 0
    sizes, waits, energy_drops = [], [], []
    while clock < horizon:
        size = len(state.birth_ranks)
        growth_bound, loss_bound = resize_proposal_bounds(size, first, last, *factors)

        def evaluate(elapsed, growth):
            relaxed = relax_during_hold(state, elapsed, mobility, STIFFNESS)
            source = _spectrum(relaxed, uniform, bounded_gap_hopping)
            weights, _ = canonical(source.energies, TEMPERATURE)
            drop = state.ring.energy - relaxed.ring.energy
            if growth:
                target = birth(relaxed, phases, angle, advance, TIME, STIFFNESS, GRID, running=True)
                target_spectrum = _spectrum(target, uniform, bounded_gap_hopping)
                actual = _growth(relaxed, target, source, target_spectrum, weights, baths, uniform)
                return actual, growth_bound, (target, drop)

            slot = int(rng.integers(size)) if all_sites else None
            target = loss(relaxed, TIME, STIFFNESS, slot=slot)
            target_spectrum = _spectrum(target, uniform, bounded_gap_hopping)
            actual = _loss(target, relaxed, target_spectrum, source, weights, baths, uniform)
            channels = size if all_sites else 1
            return actual / channels, loss_bound / channels, (target, drop)

        elapsed, accepted, attempts = sample_timed_jump(horizon - clock, growth_bound, loss_bound, rng, evaluate)
        proposals += attempts
        sizes.append(size)
        waits.append(float(elapsed))
        if accepted is None:
            relaxed = relax_during_hold(state, elapsed, mobility, STIFFNESS)
            energy_drops.append(state.ring.energy - relaxed.ring.energy)
            break
        state, drop = accepted
        energy_drops.append(drop)
        clock += elapsed

    return {"sizes": sizes, "waits": waits, "final_size": sizes[-1], "censored": True,
            "proposals": proposals, "elastic_drop_during_holds": energy_drops}


def compare_job(job):
    label, angle, advance, initial, phases, width, replicate, frozen = job
    paths = {"frozen": frozen}
    for method in ("newest", "all-site"):
        rng = np.random.default_rng([SEED, replicate])
        paths[method] = timed_walk(initial, phases, angle, advance, label == UNIFORM, width, rng,
                                   all_sites=method == "all-site")
    return {"geometry": label, "radial_step": advance, "width": width, "replicate": replicate, "paths": paths}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1, help="Parallel processes for independent bath walks")
    parser.add_argument("--v56-data", type=Path, default=Path("outputs/fraymus_v56_fixed_time.json"))
    args = parser.parse_args()
    archive = json.loads(args.v56_data.read_text(encoding="utf-8"))
    if (archive["horizon"], archive["dwell_limit"], archive["hopping"]) != (HORIZON, DWELL_LIMIT, "exponential gap"):
        raise ValueError("The frozen control must come from the matching v56 protocol")
    baseline = {(row["geometry"], row["radial_step"], row["width"], row["replicate"]): row["paths"]["frozen"]
                for row in archive["paths"]}
    output = Path("outputs")
    output.mkdir(exist_ok=True)
    max_size = WALK_CENTER + WALK_RADIUS
    specs = [(label, angle, ADVANCES[0]) for label, angle in GEOMETRIES] + [(PRIMARY, None, ADVANCES[1])]
    jobs = []
    for label, angle, advance in specs:
        phases = (deposition_history(max_size, advance) if angle is None
                  else np.remainder(np.arange(max_size) * angle, 1))
        history = grow_rings(phases, TIME, STIFFNESS)
        initial = initialize_ring(history, phases, WALK_CENTER)
        primary = label == PRIMARY and advance == ADVANCES[0]
        for width in WIDTHS:
            for replicate in range(WALK_COUNT if primary else CONTROL_REPLICATES):
                jobs.append((label, angle, advance, initial, phases, width, replicate,
                             baseline[label, advance, width, replicate]))

    paths = []
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for row in pool.map(compare_job, jobs):
            paths.append(row)
            print(f"Completed {len(paths)}/{len(jobs)} timed-relaxation comparisons.", flush=True)
    summaries = summarize_paths(paths)
    report = {"horizon": HORIZON, "dwell_limit": DWELL_LIMIT, "mobility": MOBILITY, "seed": SEED,
              "paths": paths, "summary": summaries}
    (output / "fraymus_v57_fixed_time.json").write_text(json.dumps(report, indent=2, allow_nan=False), encoding="utf-8")
    draw_results(summaries, output, version="v57")
    for row in summaries:
        for method, late in row["windows"][-1]["methods"].items():
            print(row["geometry"], row["radial_step"], row["width"], method, "late share at 377", late["time_share"][1],
                  "ratios", late["occupancy_ratio"], late["dwell_ratio"], "pass", late["passes"])


if __name__ == "__main__":
    main()
