"""v49: test whether a narrowly filtered phased bath selects Fibonacci sizes."""

from argparse import ArgumentParser
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from examples.v46_reservoir import (
    CENTERS, GEOMETRIES, HOPPING, RADIUS, REQUIRED_RATIO, SITE_COST, TEMPERATURE, WIDTHS,
    biased_reservoirs, energy_check, relative_to_neighbors,
)
from examples.v48_phased_bath import PRIMARY_WINDING, WINDINGS
from fraymus.reservoir_rates import (
    Rates, Reservoir, canonical, collective_insertion_link, grand_size_weights,
    reservoir_rates, ring_spectrum, size_steady_state, thermalized_rates,
)
from fraymus.spectral_lines import band_diagnostics, group_lines


NARROW_WIDTHS = tuple(WIDTHS[0] / 10**decade for decade in range(1, 6))
DETUNINGS = (-0.017, 0.017)
SCAN_OFFSETS = tuple(float(offset) for offset in np.linspace(-0.03, 0.03, 25))


def operating_points(winding):
    points = [(width, 0.0) for width in (*WIDTHS, *NARROW_WIDTHS)]
    if winding == PRIMARY_WINDING:
        points.extend((width, offset) for width in NARROW_WIDTHS[-2:] for offset in DETUNINGS)
    return points


def bath_pair(width, offset):
    return tuple(bath._replace(center=bath.center + offset) for bath in biased_reservoirs(width))


def interior_peaks(occupancy, dwell):
    return np.flatnonzero(
        (occupancy[1:-1] >= REQUIRED_RATIO * np.maximum(occupancy[:-2], occupancy[2:]))
        & (dwell[1:-1] >= REQUIRED_RATIO * np.maximum(dwell[:-2], dwell[2:]))
    ) + 1


def _scaled_edges(edges):
    scale = max(max(edge.growth.max(), edge.loss.max()) for edge in edges)
    return [Rates(edge.growth / scale, edge.loss / scale) for edge in edges], float(scale)


def resolved_population_check(spectra, links, driven_edges, width, center):
    first, last = RADIUS - 2, RADIUS + 2
    reference = Reservoir(TEMPERATURE, SITE_COST, SITE_COST, width)
    equilibrium_edges = [reservoir_rates(link, (reference,)) for link in links[first:last]]
    scaled_reference, _ = _scaled_edges(equilibrium_edges)
    scaled_driven, scale = _scaled_edges(driven_edges[first:last])
    row = energy_check(spectra[first:last + 1], scaled_driven, scaled_reference, center)
    row["dwell"] = [value / scale for value in row["dwell"]]
    row["stationarity_error_scaled"] = row.pop("stationarity_error")
    row["width"] = width
    row["passes"] = min(row["occupancy_ratio"], row["dwell_ratio"]) >= REQUIRED_RATIO
    return row


def measure_window(center, label, angle, rotation, *, detuning_scan=False):
    sizes = np.arange(center - RADIUS, center + RADIUS + 1)
    spectra = [ring_spectrum(size, angle, HOPPING) for size in sizes]
    weights = [canonical(spectrum.energies, TEMPERATURE)[0] for spectrum in spectra]
    equilibrium = grand_size_weights(spectra, TEMPERATURE, SITE_COST, SITE_COST)
    incident = (RADIUS - 1, RADIUS)
    windows, resolved = [], []
    for winding in ((PRIMARY_WINDING,) if detuning_scan else WINDINGS):
        links = [collective_insertion_link(lower, upper, rotation, SITE_COST, winding=winding)
                 for lower, upper in zip(spectra, spectra[1:])]
        lines = {slot: group_lines(links[slot]) for slot in incident}
        points = ([(NARROW_WIDTHS[-1], offset) for offset in SCAN_OFFSETS]
                  if detuning_scan else operating_points(winding))
        for width, offset in points:
            baths = bath_pair(width, offset)
            edges = [reservoir_rates(link, baths) for link in links]
            rates = thermalized_rates(spectra, edges, TEMPERATURE)
            state = size_steady_state(rates)
            occupancy_ratio = relative_to_neighbors(state.occupancy)
            dwell_ratio = relative_to_neighbors(state.dwell)
            bands = [{"lower_size": int(sizes[slot]), **band_diagnostics(
                links[slot], lines[slot], bath, weights[slot], weights[slot + 1])}
                for slot in incident for bath in baths]
            equilibrium_error = None
            if not detuning_scan and winding == PRIMARY_WINDING and offset == 0:
                reference = Reservoir(TEMPERATURE, SITE_COST, SITE_COST, width)
                reference_edges = [reservoir_rates(link, (reference,)) for link in links]
                fitted = size_steady_state(thermalized_rates(spectra, reference_edges, TEMPERATURE))
                equilibrium_error = float(np.max(np.abs(fitted.occupancy - equilibrium)))
            row = {
                "center": center, "geometry": label, "winding": winding, "width": width, "offset": offset,
                "sizes": sizes.tolist(), "growth": rates.growth.tolist(), "loss": rates.loss.tolist(),
                "occupancy": state.occupancy.tolist(), "dwell": state.dwell.tolist(),
                "occupancy_ratio": occupancy_ratio, "dwell_ratio": dwell_ratio,
                "passes": min(occupancy_ratio, dwell_ratio) >= REQUIRED_RATIO,
                "other_peaks": sizes[interior_peaks(state.occupancy, state.dwell)].tolist(),
                "relaxation_time": state.relaxation_time,
                "endpoint_tv_after_ten_times": state.endpoint_tv_after_ten_times,
                "equilibrium_error": equilibrium_error, "incident_bands": bands,
            }
            row["other_peaks"] = [size for size in row["other_peaks"] if size != center]
            windows.append(row)
            if (not detuning_scan and label == GEOMETRIES[0][0] and winding == PRIMARY_WINDING
                    and offset == 0 and width in NARROW_WIDTHS[-2:]):
                resolved.append(resolved_population_check(spectra, links, edges, width, center))
        primary = [row for row in windows if row["winding"] == winding
                   and (detuning_scan or (row["offset"] == 0 and row["width"] in NARROW_WIDTHS))]
        parameter = "detunings" if detuning_scan else "narrow widths"
        print(f"N={center:3d} {label:20} m={winding}: {parameter} passing "
              f"{sum(row['passes'] for row in primary)}/{len(primary)}, "
              f"dominant resolved bands {sum(b['dominant_resolved_line'] for row in primary for b in row['incident_bands'])}",
              flush=True)
    return windows, resolved


def score_conditions(windows):
    expected = {(center, geometry[0]) for center in CENTERS for geometry in GEOMETRIES}
    conditions = {}
    for row in windows:
        key = row["winding"], row["width"], row["offset"]
        conditions.setdefault(key, []).append(row)
    scores = []
    for (winding, width, offset), rows in sorted(conditions.items()):
        complete = len(rows) == len(expected) and {(row["center"], row["geometry"]) for row in rows} == expected
        golden = [row for row in rows if row["geometry"] == GEOMETRIES[0][0]]
        qualifying = [row["center"] for row in golden if row["passes"]]
        parallel_control = any(all(row["passes"] for row in rows if row["geometry"] == label)
                               for label, *_ in GEOMETRIES[1:])
        scores.append({"winding": winding, "width": width, "offset": offset,
                       "qualifying_golden_centers": qualifying,
                       "other_golden_peaks": sum(len(row["other_peaks"]) for row in golden),
                       "passes": len(qualifying) == len(CENTERS) and not parallel_control if complete else None})
    return scores


def save_results(windows, resolved, output, *, detuning_scan=False):
    output.mkdir(parents=True, exist_ok=True)
    scores = score_conditions(windows)
    name = "fraymus_v49_detuning" if detuning_scan else "fraymus_v49_linewidth"
    with (output / f"{name}.json").open("w", encoding="utf-8") as handle:
        json.dump({"windows": windows, "scores": scores, "energy_resolved": resolved,
                   "centers": CENTERS, "required_ratio": REQUIRED_RATIO,
                   "narrow_widths": NARROW_WIDTHS, "detuning_controls": DETUNINGS,
                   "detuning_scan": SCAN_OFFSETS if detuning_scan else None,
                   "primary_winding": PRIMARY_WINDING}, handle, indent=2, allow_nan=False)

    fig, axes = plt.subplots(3, 1, figsize=(9.5, 9), sharex=True, layout="constrained")
    selected = [row for row in windows if row["winding"] == PRIMARY_WINDING
                and (detuning_scan or row["offset"] == 0) and row["geometry"] == GEOMETRIES[0][0]]
    key = "offset" if detuning_scan else "width"
    for center in sorted({row["center"] for row in selected}):
        rows = sorted((row for row in selected if row["center"] == center), key=lambda row: row[key])
        values = [row[key] for row in rows]
        axes[0].plot(values, [row["occupancy_ratio"] for row in rows], "o-", ms=4, label=f"{center} sites")
        axes[1].plot(values, [row["dwell_ratio"] for row in rows], "o-", ms=4)
        axes[2].plot(values, [sum(band["dominant_resolved_line"] for band in row["incident_bands"])
                              for row in rows], "o-", ms=4)
    for axis in axes[:2]:
        axis.axhline(REQUIRED_RATIO, color="black", ls=":", label="5% criterion")
        axis.axhline(1, color="gray", lw=0.8)
    axes[0].set_ylabel("occupancy / larger neighbor")
    axes[1].set_ylabel("dwell / longer neighbor")
    xlabel = "common spectral center offset" if detuning_scan else "reservoir spectral half-width"
    axes[2].set(ylabel="dominant resolved bands", yticks=range(5), xlabel=xlabel)
    for axis in axes:
        if not detuning_scan:
            axis.set_xscale("log")
        axis.grid(alpha=0.25)
    axes[0].legend(fontsize=8, ncols=2)
    title = "common detuning scan" if detuning_scan else "linewidth sweep"
    fig.suptitle(f"v49: size selection and resolved lines, {title}")
    fig.savefig(output / f"{name}.png", dpi=150)
    plt.close(fig)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--center", type=int, choices=CENTERS, help="run one independent window")
    parser.add_argument("--detuning-scan", action="store_true", help="run the separate common-detuning scan")
    args = parser.parse_args()
    windows, resolved = [], []
    for center in ((args.center,) if args.center else CENTERS):
        for label, angle, rotation, _ in GEOMETRIES:
            thermal, energy_resolved = measure_window(center, label, angle, rotation,
                                                      detuning_scan=args.detuning_scan)
            windows.extend(thermal)
            resolved.extend(energy_resolved)
    save_results(windows, resolved, Path("outputs"), detuning_scan=args.detuning_scan)
    scores = score_conditions(windows)
    if args.center is None:
        print(f"Complete operating points passing: {sum(row['passes'] is True for row in scores)}/{len(scores)}")
    print("saved v49 rates, spectral diagnostics, and sweep plot")


if __name__ == "__main__":
    main()
