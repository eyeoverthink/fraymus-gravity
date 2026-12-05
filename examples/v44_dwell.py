"""v44: test Fibonacci dwell selection under a common open-ring rule."""

from argparse import ArgumentParser
import json
from math import sqrt
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from fraymus.model import PHI
from fraymus.ring_dynamics import time_occupation, upper_edge_state, visit_statistics


TARGETS = (233, 377, 610, 987)
RADIUS = 8
REQUIRED_RATIO = 1.05
GROWTH_RATE = 0.025
LOSS_RATE = 1.0
CONTACTS = (0.0, 1 / 3, 2 / 3)
CONTACT_WIDTH = 6
TOLERANCE = 1e-8
SWEEPS = (
    ("Golden angle", PHI**-2, 0.4),
    ("Golden angle, half step", PHI**-2, 0.2),
    ("Uniform ring", None, 0.4),
    ("Alternate irrational", sqrt(2) - 1, 0.4),
)


def center_ratios(dwell, center, tail_bound):
    """Conservative ratios of center dwell to the slower adjacent size."""
    neighbors = [center - 1, center + 1]
    return dwell[center] / np.max(dwell[neighbors] + tail_bound[neighbors], axis=0)


def measure_window(center, angle, dt, *, radius=RADIUS, edge_preparation=False):
    sizes = np.arange(center - radius, center + radius + 1)
    initial = [upper_edge_state(size, angle) for size in sizes] if edge_preparation else None
    visits = visit_statistics(sizes, angle, dt=dt, growth_rate=GROWTH_RATE, loss_rate=LOSS_RATE,
                              contacts=CONTACTS, contact_width=CONTACT_WIDTH, tolerance=TOLERANCE,
                              initial_states=initial)
    tail_bound = dt * visits.tail / -np.expm1(-GROWTH_RATE * dt)
    slow_neighbor = visits.dwell[[radius - 1, radius + 1]].mean(axis=1).max()
    average_ratio = visits.dwell[radius].mean() / slow_neighbor
    ratios = center_ratios(visits.dwell, radius, tail_bound)
    occupation = time_occupation(visits)
    return {
        "center": center,
        "sizes": sizes.tolist(),
        "dwell": visits.dwell.tolist(),
        "growth_probability": visits.growth.tolist(),
        "loss_probability": visits.loss.tolist(),
        "remaining_survival": visits.tail.tolist(),
        "stationary_time_share": occupation.tolist(),
        "mean_dwell_ratio": float(average_ratio),
        "contact_dwell_ratios_lower_bound": ratios.tolist(),
        "passes": bool(np.all(ratios >= REQUIRED_RATIO)),
    }


def selection_passes(sweeps):
    golden = sweeps[:2]
    controls = sweeps[2:]
    return (all(window["passes"] for sweep in golden for window in sweep["windows"])
            and not any(all(window["passes"] for window in sweep["windows"])
                        for sweep in controls))


def draw_results(sweeps, path):
    figure, axes = plt.subplots(2, 2, figsize=(12, 8), layout='constrained', sharex=True)
    for column, (axis, center) in enumerate(zip(axes.flat, TARGETS)):
        for sweep, marker in zip(sweeps, ('o-', '--', 's-', '^-')):
            window = sweep["windows"][column]
            dwell = np.mean(window["dwell"], axis=1)
            reference = max(dwell[RADIUS - 1], dwell[RADIUS + 1])
            axis.plot(np.asarray(window["sizes"]) - center, dwell / reference, marker,
                      ms=3, label=sweep["label"])
        axis.axhline(REQUIRED_RATIO, color='gray', ls=':', label='5% advantage')
        axis.axvline(0, color='gray', lw=0.8, alpha=0.5)
        axis.set(title=f'N = {center}', xlabel='sites relative to center',
                 ylabel='dwell / slower neighbor of center')
        axis.grid(alpha=0.25)
    axes[0, 0].legend(fontsize=8)
    figure.suptitle("v44: residence under local loss and one-site growth")
    figure.savefig(path, dpi=150)
    plt.close(figure)


def run_sweeps(output):
    print("Preregistered rule: every golden center needs a 5% advantage over both adjacent")
    print("counts for all three contacts at both time steps. Controls must fail the same pattern.")
    results = []
    for label, rotation, dt in SWEEPS:
        windows = []
        for center in TARGETS:
            window = measure_window(center, rotation, dt)
            windows.append(window)
            minimum = min(window["contact_dwell_ratios_lower_bound"])
            print(f"{label:24} dt={dt:.1f} N={center:3d}: "
                  f"mean ratio={window['mean_dwell_ratio']:.6f}, "
                  f"worst contact lower bound={minimum:.6f}, pass={window['passes']}",
                  flush=True)
        results.append({"label": label, "rotation": rotation, "dt": dt, "windows": windows})

    passed = selection_passes(results)
    print(f"Selection criterion: {'PASS' if passed else 'FAIL'}")
    with (output / "fraymus_v44_dwell.json").open("w", encoding="utf-8") as stream:
        json.dump({"required_ratio": REQUIRED_RATIO, "growth_rate": GROWTH_RATE,
                   "loss_rate": LOSS_RATE, "contacts": CONTACTS, "contact_width": CONTACT_WIDTH,
                   "survival_tolerance": TOLERANCE, "passes": passed, "sweeps": results},
                  stream, indent=2)
    draw_results(results, output / "fraymus_v44_dwell.png")
    print("saved fraymus_v44_dwell.json and fraymus_v44_dwell.png")


def run_edge_control(output):
    print("Exploratory preparation control: start in the highest-energy eigenmode.")
    print("The bath and the preregistered run are unchanged.")
    results = []
    for dt in (0.4, 0.2):
        for center in TARGETS:
            window = measure_window(center, PHI**-2, dt, radius=1, edge_preparation=True)
            results.append({"dt": dt, **window})
            minimum = min(window["contact_dwell_ratios_lower_bound"])
            print(f"dt={dt:.1f} N={center:3d}: mean ratio={window['mean_dwell_ratio']:.6f}, "
                  f"worst contact lower bound={minimum:.6f}, pass={window['passes']}", flush=True)
    with (output / "fraymus_v44_edge_control.json").open("w", encoding="utf-8") as stream:
        json.dump({"preparation": "highest-energy eigenmode", "windows": results}, stream, indent=2)
    print("saved fraymus_v44_edge_control.json")


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--edge-preparation", action="store_true",
                        help="run the exploratory upper-band-edge preparation control")
    arguments = parser.parse_args()
    output = Path("outputs")
    output.mkdir(exist_ok=True)
    if arguments.edge_preparation:
        run_edge_control(output)
    else:
        run_sweeps(output)


if __name__ == "__main__":
    main()
