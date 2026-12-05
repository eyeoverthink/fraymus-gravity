"""v47: compare coherent and site-resolved full-ring reservoir coupling."""

from functools import partial
import json
from pathlib import Path

import numpy as np

from examples.v46_reservoir import (
    CENTERS, GOLDEN, HOPPING, RADIUS, SITE_COST, WIDTHS, draw_results, measure_window, run_protocol,
)
from fraymus.reservoir_rates import collective_insertion_link, insertion_link, ring_spectrum


SITE_RESOLVED = partial(collective_insertion_link, distinguish_sites=True)


def energy_mismatch():
    """Compare the three operators at the same golden-angle insertion links."""
    rows = []
    for size in CENTERS:
        lower = ring_spectrum(size, GOLDEN, HOPPING)
        upper = ring_spectrum(size + 1, GOLDEN, HOPPING)
        mismatch = {"lower_size": size}
        for name, builder in (("local_bond", insertion_link),
                              ("collective", collective_insertion_link),
                              ("site_resolved", SITE_RESOLVED)):
            link = builder(lower, upper, GOLDEN, SITE_COST)
            rms = np.sqrt(np.average((link.energies - SITE_COST)**2, weights=link.overlap_squared))
            mismatch[name] = float(rms)
        rows.append(mismatch)
    return rows


def main():
    print("Coherent common reservoir mode; total squared link strength = 2", flush=True)
    collective = run_protocol(collective_insertion_link)
    print("\nSite-resolved control; same full-ring footprint and total strength", flush=True)
    site_resolved = run_protocol(SITE_RESOLVED)
    mismatch = energy_mismatch()
    print("\nRMS internal energy mismatch, weighted by squared amplitudes:")
    for row in mismatch:
        print(f"N={row['lower_size']:3d}: local={row['local_bond']:.6f}, "
              f"collective={row['collective']:.6f}, site-resolved={row['site_resolved']:.6f}")
    center = CENTERS[1]
    _, expanded, _ = measure_window(center, "Golden angle", GOLDEN, GOLDEN, WIDTHS[:1],
                                    link_builder=collective_insertion_link, radius=2 * RADIUS)
    boundary = expanded[0]
    print(f"Wider window at N={center}: mode={boundary['most_occupied_size']}, "
          f"bounds={boundary['sizes'][0]}..{boundary['sizes'][-1]}")

    output = Path("outputs")
    output.mkdir(exist_ok=True)
    with (output / "fraymus_v47_collective.json").open("w", encoding="utf-8") as stream:
        json.dump({"collective": collective, "site_resolved": site_resolved,
                   "energy_mismatch": mismatch, "boundary_check": boundary}, stream, indent=2)
    draw_results(collective["driven"], output / "fraymus_v47_collective.png",
                 title="v47: coherent full-ring coupling to a common reservoir")
    draw_results(site_resolved["driven"], output / "fraymus_v47_site_resolved.png",
                 title="v47 control: full-ring coupling with distinct site channels")
    print("saved v47 rates and both sweep plots")


if __name__ == "__main__":
    main()
