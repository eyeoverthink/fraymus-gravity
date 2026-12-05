"""v45: carry the quantum state through ring growth and loss."""

from argparse import ArgumentParser
import json
from math import sqrt
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from fraymus.model import PHI
from fraymus.resizing_rings import simulate_sizes
from fraymus.ring_dynamics import visit_statistics


CENTERS = (89, 233, 377)
RADIUS = 2
WALKERS = 48
BURN_TIME = 1024.0
SAMPLE_TIME = 8192.0
GROWTH_RATE = 0.025
LOSS_RATE = 0.2
CONTACTS = (0.0, 1 / 3, 2 / 3)
REQUIRED_RATIO = 1.05
GOLDEN = PHI**-2
ALTERNATE = sqrt(2) - 1
CONDITIONS = (
    ("Golden", GOLDEN, GOLDEN, 0.4),
    ("Golden, half step", GOLDEN, GOLDEN, 0.2),
    ("Uniform hopping", None, GOLDEN, 0.4),
    ("Alternate rotation", ALTERNATE, ALTERNATE, 0.4),
)


def _dwell_ratio(dwell):
    return dwell[..., RADIUS] / np.maximum(dwell[..., RADIUS - 1], dwell[..., RADIUS + 1])


def bootstrap_dwell(result, dt, rng, draws=2048):
    """Estimate the mean dwell and use whole trajectories for the ratio interval."""
    if np.any(result.visits.sum(axis=0) == 0):
        raise ValueError("At least one size has no completed visits")
    dwell = dt * result.ticks.sum(axis=0) / result.visits.sum(axis=0)
    walkers = len(result.ticks)
    multiplicities = rng.multinomial(walkers, np.full(walkers, 1 / walkers), size=draws)
    counts = multiplicities @ result.visits
    needed = counts[:, RADIUS - 1:RADIUS + 2]
    if np.any(needed == 0):
        raise ValueError("Not enough trajectory coverage to estimate the dwell ratio")
    exposure = dt * (multiplicities @ result.ticks)
    sampled = np.divide(exposure, counts, out=np.zeros_like(exposure), where=counts != 0)
    interval = np.quantile(_dwell_ratio(sampled), [0.025, 0.975])
    return dwell, float(_dwell_ratio(dwell)), interval


def measure(center, condition_index):
    label, angle, insertion_angle, dt = CONDITIONS[condition_index]
    sizes = np.arange(center - RADIUS, center + RADIUS + 1)
    width = int(round(center / 8))
    stream = np.random.SeedSequence([45, center, condition_index])
    evolution, bootstrap = (np.random.default_rng(child) for child in stream.spawn(2))
    bath = dict(dt=dt, growth_rate=GROWTH_RATE, loss_rate=LOSS_RATE, contacts=CONTACTS,
                contact_width=width)
    result = simulate_sizes(sizes, angle, insertion_angle=insertion_angle, walkers=WALKERS,
                            burn_steps=round(BURN_TIME / dt), sample_steps=round(SAMPLE_TIME / dt),
                            rng=evolution, **bath)
    dwell, ratio, interval = bootstrap_dwell(result, dt, bootstrap)
    reset = visit_statistics(sizes, angle, **bath)
    reset_dwell = reset.dwell.mean(axis=1)
    reset_ratio = float(_dwell_ratio(reset_dwell))
    disagreement = float(np.max(np.abs(np.linalg.norm(result.final_states, axis=1) - 1)))
    return {
        "center": center, "label": label, "dt": dt, "sizes": sizes.tolist(),
        "contact_width": width, "dwell": dwell.tolist(), "ratio": ratio,
        "interval": interval.tolist(), "reset_dwell": reset_dwell.tolist(),
        "reset_ratio": reset_ratio, "visits": result.visits.sum(axis=0).tolist(),
        "losses": result.losses.sum(axis=0).tolist(), "deletion_transfers": result.transfers,
        "time_share": (result.ticks.sum(axis=0) / result.ticks.sum()).tolist(),
        "max_final_norm_error": disagreement, "passes": bool(interval[0] >= REQUIRED_RATIO),
    }


def selection_passes(results):
    labels = [condition[0] for condition in CONDITIONS]
    expected = {(center, label) for center in CENTERS for label in labels}
    present = {(row["center"], row["label"]) for row in results}
    if present != expected or len(results) != len(expected):
        return None
    return (all(row["passes"] for row in results if row["label"] in labels[:2])
            and not any(all(row["passes"] for row in results if row["label"] == label)
                        for label in labels[2:]))


def save_results(results, output):
    output.mkdir(parents=True, exist_ok=True)
    passes = selection_passes(results)
    report = {"required_ratio": REQUIRED_RATIO, "walkers": WALKERS, "burn_time": BURN_TIME,
              "sample_time": SAMPLE_TIME, "growth_rate": GROWTH_RATE, "loss_rate": LOSS_RATE,
              "passes": passes, "windows": results}
    with (output / "fraymus_v45_resize.json").open("w", encoding="utf-8") as handle:
        json.dump(report, handle, indent=2)

    centers = sorted({row["center"] for row in results})
    fig, axes = plt.subplots(len(centers), 1, figsize=(9, 2.35 * len(centers)),
                             sharex=True, squeeze=False, layout="constrained")
    for axis, center in zip(axes[:, 0], centers):
        rows = [row for row in results if row["center"] == center]
        for position, row in enumerate(rows):
            lower, upper = row["interval"]
            axis.plot((lower, upper), (position, position), color="tab:blue", lw=2)
            axis.plot(row["ratio"], position, "o", color="tab:blue",
                      label="State carried, 95% interval" if position == 0 else None)
            axis.plot(row["reset_ratio"], position, "D", mfc="white", color="tab:orange",
                      label="Exact reset comparator" if position == 0 else None)
        axis.axvline(1, color="gray", lw=1)
        axis.axvline(REQUIRED_RATIO, color="black", ls=":", label="5% criterion")
        axis.set(yticks=range(len(rows)), yticklabels=[row["label"] for row in rows],
                 title=f"{center} sites", ylim=(len(rows) - 0.5, -0.5))
        axis.grid(axis="x", alpha=0.2)
    axes[0, 0].legend(loc="upper left", bbox_to_anchor=(0, 1.35), ncols=3, fontsize=8)
    axes[-1, 0].set_xlabel("center dwell / slower immediate neighbor")
    fig.savefig(output / "fraymus_v45_resize.png", dpi=150)
    plt.close(fig)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--center", type=int, choices=CENTERS, help="run one independent window")
    arguments = parser.parse_args()
    active_centers = (arguments.center,) if arguments.center else CENTERS
    results = []
    for center in active_centers:
        for condition in range(len(CONDITIONS)):
            row = measure(center, condition)
            results.append(row)
            lower, upper = row["interval"]
            print(f"N={center:3d} {row['label']:21} "
                  f"carry={row['ratio']:.5f} [{lower:.5f}, {upper:.5f}], "
                  f"reset={row['reset_ratio']:.5f}, visits={min(row['visits'])} min", flush=True)
    save_results(results, Path("outputs"))
    if selection_passes(results) is not None:
        print(f"Selection criterion: {'PASS' if selection_passes(results) else 'FAIL'}")


if __name__ == "__main__":
    main()
