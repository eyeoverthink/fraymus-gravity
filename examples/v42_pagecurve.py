"""v42: an entropy envelope on a prescribed Fibonacci evaporation ladder.

The hole budget is ln F_(F_k-1) at each rung. The radiated budget is the
difference from the initial value, and min(radiated, remaining) is the
Page-style envelope. Its normalized peak tends to phi^-2; the two
near-peak rungs are split at finite size.
"""

import numpy as np
import matplotlib.pyplot as plt
from fraymus.entropy import fibonacci, vacuum_entropy
from fraymus.model import PHI


def page_curve(top_rung=20):
    """Return rungs, cell counts, remaining entropy, and the envelope."""
    if top_rung < 5:
        raise ValueError("The initial rung must have positive vacuum entropy")
    rungs = np.arange(top_rung, 2, -1)
    cells = np.array([fibonacci(rung) for rung in rungs])
    remaining = np.array([vacuum_entropy(count) for count in cells])
    radiated = remaining[0] - remaining
    return rungs, cells, remaining, np.minimum(radiated, remaining)


def main():
    rungs, cells, remaining, envelope = page_curve()
    initial = remaining[0]
    radiated = initial - remaining
    bursts = -np.diff(remaining)
    peak_index = np.argmax(envelope)
    asymptote = PHI**-2
    print(f"S_0 = {initial:.6f} nats")
    print(f"Envelope: k={rungs[1]} gives {envelope[1]/initial:.9f} S_0, "
          f"k={rungs[2]} gives {envelope[2]/initial:.9f} S_0")
    print(f"Finite split: {abs(envelope[1] - envelope[2]):.6f} nats; "
          f"peak at k={rungs[peak_index]}, asymptote {asymptote:.9f} S_0")
    print(f"Remnant: N={cells[-1]}, S={remaining[-1]:.1f}, "
          f"E={envelope[-1]:.1f}; total budget transferred={radiated[-1]:.6f} nats")
    print(f"First burst: {bursts[0] / initial:.4%} of the initial budget")

    fig, axes = plt.subplots(2, 2, figsize=(14, 9), layout='constrained')
    budget, comparison, burst_plot, time_plot = axes.ravel()
    steps = rungs[0] - rungs

    budget.plot(steps, remaining / initial, 'o-', color='teal', label='remaining')
    budget.plot(steps, radiated / initial, 's-', color='darkorange', label='radiated budget')
    budget.plot(steps, envelope / initial, 'D-', color='crimson', label='Page-style envelope')
    budget.scatter(steps[1:3], envelope[1:3] / initial, c='gold', ec='black', zorder=4)
    budget.set(xlabel='rungs descended', ylabel='fraction of initial entropy',
               title='A) Exact budgets on the Fibonacci ladder')
    budget.legend()

    mass_fraction = np.sqrt(cells / cells[0])
    comparison.plot(mass_fraction, envelope / initial, 'D-', color='crimson',
                    label='sampled rungs')
    continuum = np.linspace(0, 1, 200)
    comparison.plot(continuum, np.minimum(1 - continuum**2, continuum**2),
                    '--', color='gray', label='continuum envelope')
    comparison.axhline(asymptote, color='darkgoldenrod', ls=':', label='large-rung limit')
    comparison.set(xlabel='M / M_0', ylabel='envelope / initial entropy',
                   title='B) Finite peak split and continuum comparison')
    comparison.legend()

    positive = bursts > 0
    burst_plot.semilogy(rungs[:-1][positive], bursts[positive] / initial, 'o-', color='purple')
    burst_plot.set(xlabel='departure rung', ylabel='fraction of initial entropy',
                   title='C) Budget transferred per step (positive drops)')

    dwell = np.exp(6 * (1 - 2 * PHI**(-rungs[:-1].astype(float))))
    time = np.r_[0, np.cumsum(dwell)]
    time_plot.step(time, remaining / initial, where='post', color='teal', label='remaining')
    time_plot.step(time, envelope / initial, where='post', color='crimson', label='envelope')
    time_plot.set(xlabel='illustrative dwell units', ylabel='fraction of initial entropy',
                  title='D) Illustration with v40 dwell weights')
    time_plot.legend()

    for axis in axes.ravel():
        axis.grid(alpha=0.3)
    fig.suptitle('v42: exact Fibonacci entropy budgets and a Page-style envelope')
    fig.savefig('outputs/fraymus_v42_pagecurve.png', dpi=120)
    print("saved fraymus_v42_pagecurve.png")


if __name__ == '__main__':
    main()
