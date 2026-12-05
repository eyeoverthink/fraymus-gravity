"""v55: replay v54's long neighbor waits and separate the rate factors."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

import numpy as np
from numpy.testing import assert_allclose, assert_array_equal

from examples.v46_reservoir import HOPPING, SITE_COST, TEMPERATURE, biased_reservoirs
from examples.v51_relaxed_ring import STIFFNESS
from examples.v52_growth_front import PRIMARY
from examples.v53_live_geometry import ADVANCES, GRID, TIME, WALK_CENTER, WALK_COUNT, WALK_RADIUS, WALK_SEED, WALK_STEPS, _spectrum, frozen_rates
from examples.v54_site_loss import EXTENSION_SEED, RETRY_SEED, STEPS, trajectory
from fraymus.growth_front import deposition_history, grow_rings
from fraymus.live_growth import birth, initialize_ring
from fraymus.reservoir_rates import canonical, collective_insertion_link
from fraymus.site_loss import deletion_geometries, resolve_deletion


INTERVENTIONS = ("actual", "no_elastic_step", "ground_levels_aligned", "flat_band", "no_occupation_factor", "zero_winding")


def decompose_link(lower, upper, lower_spec, upper_spec, slot, weights, baths, *, growth):
    """Remove one contribution at a time from the frozen pair's rate formula."""
    phased = collective_insertion_link(lower_spec, upper_spec, None, SITE_COST, winding=1,
                                       coordinates=lower.ring.coordinates, position=slot)
    unphased = collective_insertion_link(lower_spec, upper_spec, None, SITE_COST, position=slot)
    shift = upper.ring.energy - lower.ring.energy
    ground_step = upper_spec.energies.min() - lower_spec.energies.min()
    weighted = phased.overlap_squared * (weights[:, None] if growth else weights[None, :])
    weighted_unphased = unphased.overlap_squared * (weights[:, None] if growth else weights[None, :])
    signs = 1 if growth else -1
    actual = phased.energies + shift
    variants = np.zeros(len(INTERVENTIONS))
    for bath in baths:
        def spectral(energies):
            return bath.strength / (1 + ((energies - bath.center) / bath.width)**2)

        def population(energies):
            return np.exp(-np.logaddexp(0, signs * (energies - bath.chemical_potential) / bath.temperature))

        band = spectral(actual)
        bath_weight = population(actual)
        variants[0] += np.sum(weighted * band * bath_weight)
        variants[1] += np.sum(weighted * spectral(phased.energies) * population(phased.energies))
        aligned = actual - ground_step
        variants[2] += np.sum(weighted * spectral(aligned) * population(aligned))
        variants[3] += bath.strength * np.sum(weighted * bath_weight)
        variants[4] += np.sum(weighted * band)
        variants[5] += np.sum(weighted_unphased * band * bath_weight)
    return variants


def inspect_state(state, phases, width, bounds, *, compare_ranks=None, bond_law=None):
    spectrum = _spectrum(state, False, bond_law)
    weights, _ = canonical(spectrum.energies, TEMPERATURE)
    size = len(state.birth_ranks)
    baths = biased_reservoirs(width)
    differences = size * state.ring.gaps
    shortest = int(np.argmin(differences))
    pair = state.birth_ranks[[shortest, (shortest + 1) % size]].tolist()
    bonds = (HOPPING * np.reciprocal(differences) / np.reciprocal(differences).mean() if bond_law is None
             else bond_law(state.ring.gaps, HOPPING))
    higher_rates = np.zeros(len(INTERVENTIONS))
    higher_ground, higher_elastic = None, None
    if size < bounds[1]:
        child = birth(state, phases, None, ADVANCES[0], TIME, STIFFNESS, GRID, running=True)
        child_spec = _spectrum(child, False, bond_law)
        higher_ground = float(child_spec.energies.min())
        higher_elastic = child.ring.energy
        higher_rates = decompose_link(state, child, spectrum, child_spec, child.ring.insertion, weights, baths, growth=True)

    lower_rates = np.zeros(len(INTERVENTIONS))
    site_rates, lower_ground, lower_elastic = [], [], []
    if size > bounds[0]:
        candidates = deletion_geometries(state, TIME, STIFFNESS)
        for slot in range(size):
            parent = resolve_deletion(state, candidates, slot)
            parent_spec = _spectrum(parent, False, bond_law)
            site = decompose_link(parent, state, parent_spec, spectrum, slot, weights, baths, growth=False) / size
            lower_rates += site
            site_rates.append(float(site[0]))
            lower_ground.append(float(parent_spec.energies.min()))
            lower_elastic.append(parent.ring.energy)

    index = {int(rank): i for i, rank in enumerate(state.birth_ranks)}
    original_pair_gap = None
    if compare_ranks is not None and set(compare_ranks) <= index.keys():
        left, right = (index[rank] for rank in compare_ranks)
        original_pair_gap = float(size * ((state.ring.coordinates[right] - state.ring.coordinates[left]) % 1))
    event_rates = {name: {"growth": float(birth_rate), "loss": float(loss_rate), "total": float(birth_rate + loss_rate)}
                   for name, birth_rate, loss_rate in zip(INTERVENTIONS, higher_rates, lower_rates)}
    return {"size": size, "elastic_energy": state.ring.energy, "minimum_gap_in_mean_units": float(differences[shortest]),
            "shortest_gap_birth_ranks": pair, "trap_pair_gap_in_mean_units": original_pair_gap,
            "largest_bond_hopping": float(max(bonds)), "ground_energy": float(spectrum.energies.min()),
            "ground_weight": float(weights[np.argmin(spectrum.energies)]), "child_ground": higher_ground,
            "child_elastic": higher_elastic, "loss_parent_ground_extrema": [min(lower_ground), max(lower_ground)] if lower_ground else [],
            "loss_parent_elastic_extrema": [min(lower_elastic), max(lower_elastic)] if lower_elastic else [],
            "site_loss_rates": site_rates, "rates": event_rates}


def replay_case(row):
    """Recover the states around an archived jump using the original hopping law."""
    width, replicate, event, path = row
    sizes = np.arange(WALK_CENTER - WALK_RADIUS, WALK_CENTER + WALK_RADIUS + 1)
    phases = deposition_history(int(sizes[-1]), ADVANCES[0])
    history = grow_rings(phases, TIME, STIFFNESS)
    initial = initialize_ring(history, phases, WALK_CENTER)
    reference = frozen_rates(history, sizes, False)[width]
    prefix = np.random.default_rng(WALK_SEED).random((WALK_COUNT, WALK_STEPS, 2))[replicate]
    suffix = np.random.default_rng([EXTENSION_SEED, replicate]).random((STEPS - WALK_STEPS, 2))
    draws = np.concatenate((prefix, suffix))[:event]
    observed = {}

    def capture(state):
        jump = state.tick - initial.tick + 1
        if jump in (event - 1, event):
            observed[jump] = state

    base = trajectory(initial, phases, None, ADVANCES[0], False, reference, width, draws,
                      np.random.default_rng([RETRY_SEED, replicate]), method="all-site", observer=capture)
    assert_array_equal(base["sizes"], path["sizes"][:event])
    assert_allclose(base["waits"], path["waits"][:event], atol=0, rtol=1e-11)
    metadata = {"width": width, "replicate": replicate, "event": event,
                "observed_wait": base["waits"][-1], "previous_wait": base["waits"][-2]}
    return metadata, observed[event - 1], observed[event], phases, (int(sizes[0]), int(sizes[-1]))


def trace_case(row):
    metadata, previous, trapped, phases, bounds = replay_case(row)
    width = metadata["width"]
    trap = inspect_state(trapped, phases, width, bounds)
    before = inspect_state(previous, phases, width, bounds, compare_ranks=trap["shortest_gap_birth_ranks"])
    return {**metadata, "trap": trap, "previous": before}


def select_cases(archived):
    """Select the same two archived neighbor stalls used by v55."""
    jobs = []
    for width, size in ((0.18, 376), (0.36, 378)):
        primary = [row for row in archived["paths"] if row["geometry"] == PRIMARY
                   and row["radial_step"] == ADVANCES[0] and row["width"] == width]
        _, replicate, event = max((wait, row["replicate"], index + 1) for row in primary
                                  for index, (count, wait) in enumerate(zip(row["paths"]["all-site"]["sizes"],
                                                                           row["paths"]["all-site"]["waits"]))
                                  if count == size and index >= STEPS // 2)
        path = next(row["paths"]["all-site"] for row in primary if row["replicate"] == replicate)
        jobs.append((width, replicate, event, path))
    return jobs


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--v54-data", type=Path, default=Path("outputs/fraymus_v54_site_loss.json"))
    args = parser.parse_args()
    archived = json.loads(args.v54_data.read_text(encoding="utf-8"))
    jobs = select_cases(archived)
    with ProcessPoolExecutor(max_workers=len(jobs)) as pool:
        results = list(pool.map(trace_case, jobs))
    output = Path("outputs")
    output.mkdir(exist_ok=True)
    (output / "fraymus_v55_traps.json").write_text(json.dumps(results, indent=2, allow_nan=False), encoding="utf-8")
    for row in results:
        for name in ("previous", "trap"):
            state = row[name]
            print(row["width"], name, "size", state["size"], "minimum gap", state["minimum_gap_in_mean_units"],
                  "ground energy", state["ground_energy"], "ground weight", state["ground_weight"], flush=True)
            print(state["rates"], flush=True)


if __name__ == "__main__":
    main()
