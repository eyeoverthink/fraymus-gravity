"""Charge-preserving path-register model for the v43 evaporation experiment."""

from functools import lru_cache
from math import fsum, log
from typing import NamedTuple

import numpy as np

from .entropy import fibonacci, vacuum_channels


VACUUM, TAU = 0, 1
NEUTRAL_MODES = 3
FIXED_REMNANT = (VACUUM, TAU, VACUUM)
READY_TO_RELEASE = (*FIXED_REMNANT, TAU)
EULER_GAMMA = 0.5772156649015329


class Radiation(NamedTuple):
    pair_charge: int
    mode: int
    outer_path: tuple
    lone_tau_emitted: bool = False


def fusion_outputs(left, right):
    """Return the allowed outputs for two Fibonacci charges."""
    return (VACUUM, TAU) if left == right == TAU else (left + right,)


def valid_path(path):
    """Test the edges of a path that adds one tau at each step."""
    return bool(path) and all(charge in (VACUUM, TAU) for charge in path) and all(
        after in fusion_outputs(before, TAU) for before, after in zip(path, path[1:])
    )


@lru_cache(maxsize=None)
def fusion_paths(cells, charge):
    """List left-associated paths from vacuum to the specified charge."""
    if cells < 0 or charge not in (VACUUM, TAU):
        raise ValueError("Expected a nonnegative cell count and a Fibonacci charge")
    if cells == 0:
        return ((VACUUM,),) if charge == VACUUM else ()
    return tuple(
        (*path, charge)
        for parent in (VACUUM, TAU) if charge in fusion_outputs(parent, TAU)
        for path in fusion_paths(cells - 1, parent)
    )


def ladder(top_rung):
    """Return the prescribed cell counts, including the two-cell endpoint."""
    if top_rung < 5:
        raise ValueError("v43 requires an initial rung of at least five cells")
    return tuple(fibonacci(rank) for rank in range(top_rung, 2, -1))


def terminal_codewords(charge):
    """List the pair-charge and neutral-mode labels compatible with a sector."""
    return tuple((pair, mode) for pair in (VACUUM, TAU)
                 if charge in fusion_outputs(TAU, pair)
                 for mode in range(NEUTRAL_MODES))


def emit(remaining, outside, next_cells):
    """Apply one emission to a basis path and the previously emitted register."""
    cells = len(remaining) - 1
    if isinstance(outside, Radiation):
        if remaining != READY_TO_RELEASE or next_cells != 2 or outside.lone_tau_emitted:
            raise ValueError("The final tau can only be released from the prepared three-cell state")
        return FIXED_REMNANT, outside._replace(lone_tau_emitted=True)
    if not outside or remaining[-1] != outside[0]:
        raise ValueError("The endpoints at the remaining-radiation cut must match")
    if 5 <= next_cells < cells:
        return remaining[:next_cells + 1], remaining[next_cells:] + outside[1:]
    if cells == 5 and next_cells == 3:
        charge = remaining[-1]
        rank = fusion_paths(5, charge).index(remaining)
        pair_charge, mode = terminal_codewords(charge)[rank]
        return READY_TO_RELEASE, Radiation(pair_charge, mode, outside)
    raise ValueError("The terminal encoder acts at the five-to-three-cell step")


def encode_basis(path, counts):
    """Evolve a vacuum basis path and return its final radiation word."""
    if not valid_path(path) or path[0] != VACUUM or path[-1] != VACUUM:
        raise ValueError("Expected a vacuum-to-vacuum input fusion path")
    if counts[0] != len(path) - 1:
        raise ValueError("The initial rung must match the input path")
    outside = (VACUUM,)
    for next_cells in counts[1:]:
        path, outside = emit(path, outside, next_cells)
    if path != FIXED_REMNANT:
        raise ValueError("The ladder must include the release to the fixed remnant")
    return outside


def decode_basis(word):
    """Recover a basis path using only radiation in the final code subspace."""
    if not word.lone_tau_emitted or not valid_path(word.outer_path) or word.outer_path[-1] != VACUUM:
        raise ValueError("Expected a complete vacuum radiation word")
    charge = word.outer_path[0]
    rank = terminal_codewords(charge).index((word.pair_charge, word.mode))
    paths = fusion_paths(5, charge)
    if rank >= len(paths):
        raise ValueError("The radiation word is outside the encoder image")
    return paths[rank] + word.outer_path[1:]


def encode_state(paths, counts, amplitudes):
    """Apply the basis injection linearly, leaving any trailing reference axis intact."""
    if len(paths) != len(amplitudes):
        raise ValueError("Expected an amplitude row for every basis path")
    words = {encode_basis(path, counts): row for path, row in zip(paths, amplitudes)}
    if len(words) != len(paths):
        raise ValueError("The encoded paths must have distinct radiation words")
    return words


def recover_state(words, paths):
    """Apply the inverse code to radiation, in the requested input basis order."""
    recovered = {decode_basis(word): row for word, row in words.items()}
    return np.asarray([recovered[path] for path in paths])


def sector_dimensions(remaining, emitted):
    """Return the matching-charge dimensions at a cut of a vacuum state."""
    return ((vacuum_channels(remaining), vacuum_channels(emitted)),
            (fibonacci(remaining), fibonacci(emitted)))


def reduced_entropy(blocks):
    """Compute ordinary von Neumann entropy with the cut charge retained."""
    probabilities = np.concatenate([
        np.linalg.svd(block, compute_uv=False)**2 for block in blocks if block.size
    ])
    probabilities = probabilities[probabilities > 0]
    if not probabilities.size:
        raise ValueError("The reduced spectrum requires a nonzero state")
    probabilities /= probabilities.sum()
    entropy = -np.dot(probabilities, np.log(probabilities))
    return float(entropy) if len(probabilities) > 1 else 0.0


@lru_cache(maxsize=None)
def _cut_coordinates(cells, remaining):
    """Index the enumerated vacuum paths in charge-resolved coefficient blocks."""
    emitted = cells - remaining
    indices = []
    for charge in (VACUUM, TAU):
        rows = {path: rank for rank, path in enumerate(fusion_paths(remaining, charge))}
        cols = {path: rank for rank, path in enumerate(fusion_paths(emitted, charge))}
        entries = [(rank, rows[path[:remaining + 1]], cols[path[remaining:][::-1]])
                   for rank, path in enumerate(fusion_paths(cells, VACUUM))
                   if path[remaining] == charge]
        indices.append((len(rows), len(cols), np.asarray(entries, dtype=int).reshape(-1, 3).T))
    return tuple(indices)


def cut_entropy(amplitudes, cells, remaining):
    """Trace the radiation path register of an enumerated pure input at a cut."""
    amplitudes = np.asarray(amplitudes)
    if not 0 <= remaining <= cells or amplitudes.shape != (vacuum_channels(cells),):
        raise ValueError("Expected a vacuum-sector state vector and a cut within the net")
    blocks = []
    for rows, cols, (source, left, right) in _cut_coordinates(cells, remaining):
        block = np.zeros((rows, cols), dtype=amplitudes.dtype)
        block[left, right] = amplitudes[source]
        blocks.append(block)
    return reduced_entropy(blocks)


def harmonic(count):
    """Evaluate H_count without converting very large dimensions to floats."""
    if count <= 128:
        return fsum(1 / term for term in range(1, count + 1))
    reciprocal = 1 / count
    return (log(count) + EULER_GAMMA + reciprocal / 2
            - reciprocal**2 / 12 + reciprocal**4 / 120 - reciprocal**6 / 252)


def mean_cut_entropy(remaining, emitted):
    """Ordinary charge-resolved Haar mean for a vacuum fusion-space cut."""
    if remaining == 0 or emitted == 0:
        return 0.0
    dimensions = sector_dimensions(remaining, emitted)
    total = sum(left * right for left, right in dimensions)
    return harmonic(total) - fsum(
        (smaller * larger / total) * (harmonic(larger) + (smaller - 1) / (2 * larger))
        for smaller, larger in (sorted(pair) for pair in dimensions)
        if smaller
    )


def mean_evaporation_curve(counts):
    """Evaluate the Haar benchmark, including the fixed post-encoder states."""
    cells = counts[0]
    return np.array([mean_cut_entropy(remaining, cells - remaining) if remaining >= 5 else 0.0
                     for remaining in counts])
