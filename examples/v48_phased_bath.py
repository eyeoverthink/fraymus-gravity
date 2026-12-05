"""v48: test fixed spatial phase windings of the common bath mode."""

from functools import partial
import json
from pathlib import Path

import numpy as np

from examples.v46_reservoir import CENTERS, GOLDEN, HOPPING, SITE_COST, draw_results, run_protocol
from fraymus.reservoir_rates import collective_insertion_link, ring_spectrum


WINDINGS = (0, 1, 2)
PRIMARY_WINDING = 1


def phase_diagnostics():
    """Measure interference effects and test the phase-reversal and site-label controls."""
    diagnostics = []
    for size in CENTERS:
        lower = ring_spectrum(size, GOLDEN, HOPPING)
        upper = ring_spectrum(size + 1, GOLDEN, HOPPING)
        arguments = (lower, upper, GOLDEN, SITE_COST)
        equal_phase = collective_insertion_link(*arguments)
        tagged = collective_insertion_link(*arguments, distinguish_sites=True)
        reference = equal_phase.overlap_squared / equal_phase.overlap_squared.sum()
        equal_rms = np.sqrt(np.average((equal_phase.energies - SITE_COST)**2, weights=reference))
        for winding in WINDINGS[1:]:
            phased = collective_insertion_link(*arguments, winding=winding)
            reverse = collective_insertion_link(*arguments, winding=-winding)
            tagged_phased = collective_insertion_link(*arguments, distinguish_sites=True, winding=winding)
            weights = phased.overlap_squared / phased.overlap_squared.sum()
            diagnostics.append({
                "lower_size": size, "winding": winding,
                "equal_phase_rms_mismatch": float(equal_rms),
                "rms_mismatch": float(np.sqrt(np.average((phased.energies - SITE_COST)**2, weights=weights))),
                "transition_weight_tv": float(0.5 * np.abs(weights - reference).sum()),
                "phase_reversal_error": float(np.max(np.abs(
                    phased.overlap_squared - reverse.overlap_squared))),
                "tagged_phase_error": float(np.max(np.abs(
                    tagged.overlap_squared - tagged_phased.overlap_squared))),
            })
    return diagnostics


def main():
    reports = {}
    for winding in WINDINGS:
        print(f"\nFixed phase winding m={winding}", flush=True)
        reports[str(winding)] = run_protocol(partial(collective_insertion_link, winding=winding))

    print("\nTransition diagnostics on golden-angle links:")
    diagnostics = phase_diagnostics()
    for row in diagnostics:
        print(f"N={row['lower_size']:3d} m={row['winding']}: "
              f"RMS mismatch {row['equal_phase_rms_mismatch']:.6f} -> {row['rms_mismatch']:.6f}; "
              f"transition-weight TV={row['transition_weight_tv']:.6f}; "
              f"sign error={row['phase_reversal_error']:.2e}, "
              f"site-resolved phase error={row['tagged_phase_error']:.2e}")

    output = Path("outputs")
    output.mkdir(exist_ok=True)
    with (output / "fraymus_v48_phase.json").open("w", encoding="utf-8") as stream:
        json.dump({"primary_winding": PRIMARY_WINDING, "windings": reports,
                   "phase_diagnostics": diagnostics}, stream, indent=2)
    draw_results(reports[str(PRIMARY_WINDING)]["driven"], output / "fraymus_v48_phase.png",
                 title="v48: collective bath phase with one spatial winding")
    print("saved v48 rates, phase diagnostics, and primary sweep plot")


if __name__ == "__main__":
    main()
