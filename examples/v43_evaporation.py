"""v43: charge-resolved Page curves and reference recovery.

The prescribed ladder emits outer fusion paths. On the 5 -> 3 step,
two outgoing anyons carry one of three coherent, charge-neutral
wave-packet modes. A local code releases the remaining tau on the
3 -> 2 step and leaves a fixed vacuum remnant.
"""

from math import log
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from examples.v42_pagecurve import page_curve
from fraymus.entropy import vacuum_channels
from fraymus.evaporation import (
    NEUTRAL_MODES, VACUUM, cut_entropy, encode_state, fusion_paths, ladder,
    mean_cut_entropy, mean_evaporation_curve, recover_state, reduced_entropy,
    terminal_codewords,
)
from fraymus.model import PHI


def reference_trial(paths, counts, rng):
    """Encode and recover one half of a maximally entangled reference state."""
    logical_rank = 3
    gaussian = rng.normal(size=(len(paths), logical_rank))
    gaussian = gaussian + 1j * rng.normal(size=gaussian.shape)
    code, _ = np.linalg.qr(gaussian)
    initial = code / np.sqrt(logical_rank)
    encoded = encode_state(paths, counts, initial)
    recovered = recover_state(encoded, paths)
    fidelity = min(1.0, float(abs(np.vdot(initial, recovered))**2))
    return fidelity, len(encoded)


def mode_loss_control(counts):
    """Encode a Bell pair whose logical basis words differ only in wave-packet mode."""
    suffix = next(path for path in fusion_paths(counts[0] - 5, VACUUM))
    paths = tuple(prefix + suffix[1:] for prefix in fusion_paths(5, VACUUM)[:2])
    initial = np.eye(2, dtype=complex) / np.sqrt(2)
    encoded = encode_state(paths, counts, initial)
    recovered = recover_state(encoded, paths)
    kept_fidelity = float(abs(np.vdot(initial, recovered))**2)

    labels = {(word.pair_charge, word.outer_path) for word in encoded}
    if len(labels) != 1:
        raise ValueError("The control codewords must share the radiation label after mode loss")
    mode_reference = np.zeros((NEUTRAL_MODES, 2), dtype=complex)
    for word, row in encoded.items():
        mode_reference[word.mode] = row
    reference_after_loss = mode_reference.T @ mode_reference.conj()
    bell_fidelity_bound = float(np.max(np.linalg.eigvalsh(reference_after_loss)) / 2)
    return kept_fidelity, bell_fidelity_bound


def sampled_curves(paths, counts, rng, samples=24):
    """Sample reduced-state entropy at each prescribed cut of a Haar input."""
    values = []
    for _ in range(samples):
        amplitudes = rng.normal(size=len(paths)) + 1j * rng.normal(size=len(paths))
        amplitudes /= np.linalg.norm(amplitudes)
        encoded = encode_state(paths, counts, amplitudes)
        fixed_block = np.array(list(encoded.values()))[None, :]
        endpoint_entropy = reduced_entropy((fixed_block,))
        values.append([
            cut_entropy(amplitudes, counts[0], remaining) if remaining >= 5 else endpoint_entropy
            for remaining in counts
        ])
    return np.array(values)


def main():
    counts = ladder(8)
    cells = counts[0]
    paths = fusion_paths(cells, VACUUM)
    rng = np.random.default_rng(43)
    total = len(paths)
    bare_capacity = vacuum_channels(cells - 2)
    fidelity, used_words = reference_trial(paths, counts, rng)
    kept_fidelity, loss_bound = mode_loss_control(counts)
    for charge in (0, 1):
        inputs = len(fusion_paths(5, charge))
        outputs = len(terminal_codewords(charge))
        print(f"Terminal sector {charge}: {inputs} input dimensions, {outputs} output dimensions")
    print(f"N={cells}: input {total}, bare radiation {bare_capacity}, "
          f"with 3 modes {NEUTRAL_MODES * bare_capacity}, code uses {used_words}")
    print(f"Rank-3 reference recovery fidelity: {fidelity:.12f}")
    print(f"Mode-loss control: intact Bell fidelity {kept_fidelity:.12f}; "
          f"after tracing out mode, best Bell fidelity <= {loss_bound:.6f}")

    scale = log(total)
    exact = mean_evaporation_curve(counts) / scale
    sampled = sampled_curves(paths, counts, rng) / scale
    mean = sampled.mean(axis=0)
    error = sampled.std(axis=0, ddof=1) / np.sqrt(len(sampled))
    _, _, entropy, budget = page_curve(8)
    print("N_remaining, Haar mean / S0, sampled mean / S0, sample SEM / S0, v42 envelope / S0")
    for remaining, expected, measured, stderr, envelope in zip(
            counts, exact, mean, error, budget / entropy[0]):
        print(f"{remaining:2d}  {expected:.9f}  {measured:.9f}  {stderr:.9f}  {envelope:.9f}")

    ranks = (6, 7, 8, 10, 12, 16, 20, 24)
    peaks, finer = [], []
    for rank in ranks:
        schedule = ladder(rank)
        initial = schedule[0]
        normalization = log(vacuum_channels(initial))
        peak = np.max(mean_evaporation_curve(schedule)) / normalization
        half_cut = mean_cut_entropy(initial // 2, initial - initial // 2) / normalization
        peaks.append(peak)
        finer.append(half_cut)
        print(f"K={rank:2d}, N={initial:5d}: peak / S0={peak:.9f}, half-cut / S0={half_cut:.9f}")

    fig, (curve_axis, limits_axis) = plt.subplots(1, 2, figsize=(12, 4.8),
                                                layout='constrained')
    steps = np.arange(len(counts))
    curve_axis.plot(steps, exact, 'o-', label='charge-resolved Haar mean')
    curve_axis.errorbar(steps, mean, yerr=error, fmt='s', capsize=3, label='pure-state samples ± SEM')
    curve_axis.plot(steps, budget / entropy[0], '--', label='v42 budget envelope')
    curve_axis.set(xticks=steps, xticklabels=counts, xlabel='remaining anyons',
                   ylabel='entropy / log(initial dimension)', title='21 initial anyons')
    limits_axis.plot(ranks, peaks, 'o-', label='peak on Fibonacci ladder')
    limits_axis.plot(ranks, finer, 's--', label='near-half cut of same state space')
    limits_axis.axhline(PHI**-2, color='gray', ls=':', label='1/φ² limit')
    limits_axis.set(xlabel='initial Fibonacci rung', ylabel='entropy / log(initial dimension)',
                    title='Ladder sampling and the finer-cut control')
    for axis in (curve_axis, limits_axis):
        axis.legend()
        axis.grid(alpha=0.3)
    output = Path('outputs/fraymus_v43_evaporation.png')
    output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output, dpi=150)
    print(f"saved {output}")


if __name__ == '__main__':
    main()
