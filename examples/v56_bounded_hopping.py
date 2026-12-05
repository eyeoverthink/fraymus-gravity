"""v56: replace divergent inverse-gap hopping and repeat the v55 experiments."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

from examples.v55_fixed_time import run_fixed_time
from examples.v55_trap_trace import inspect_state, replay_case, select_cases
from fraymus.ring_dynamics import bounded_gap_hopping


def compare_trap(job):
    """Apply both hopping laws to the replayed states and their proposed destinations."""
    metadata, previous, trapped, phases, bounds = replay_case(job)
    width = metadata["width"]
    comparisons = {}
    for name, law in (("inverse_gap", None), ("bounded", bounded_gap_hopping)):
        trap = inspect_state(trapped, phases, width, bounds, bond_law=law)
        before = inspect_state(previous, phases, width, bounds, compare_ranks=trap["shortest_gap_birth_ranks"], bond_law=law)
        comparisons[name] = {"trap": trap, "previous": before}
    return {**metadata, **comparisons}


def run_replays(source):
    archive = json.loads(source.read_text(encoding="utf-8"))
    with ProcessPoolExecutor(max_workers=2) as pool:
        comparisons = list(pool.map(compare_trap, select_cases(archive)))
    output = Path("outputs")
    output.mkdir(exist_ok=True)
    (output / "fraymus_v56_traps.json").write_text(json.dumps(comparisons, indent=2, allow_nan=False), encoding="utf-8")
    for row in comparisons:
        for model in ("inverse_gap", "bounded"):
            trap = row[model]["trap"]
            print(f"Width {row['width']}, size {trap['size']}, {model}: ground {trap['ground_energy']:.6g}, "
                  f"max hopping {trap['largest_bond_hopping']:.6g}, "
                  f"escape rate {trap['rates']['actual']['total']:.6g}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phase", nargs="?", choices=("all", "replay", "fixed-time"), default="all")
    parser.add_argument("--v54-data", type=Path, default=Path("outputs/fraymus_v54_site_loss.json"))
    parser.add_argument("--workers", type=int, default=1, help="Parallel processes for independent bath walks")
    args = parser.parse_args()
    if args.phase in ("all", "replay"):
        run_replays(args.v54_data)
    if args.phase in ("all", "fixed-time"):
        run_fixed_time(args.workers, bond_law=bounded_gap_hopping, version="v56")


if __name__ == "__main__":
    main()
