"""Resolution diagnostics for reservoir-weighted transition spectra."""

from typing import NamedTuple

import numpy as np

from .reservoir_rates import reservoir_rates


class SpectralLines(NamedTuple):
    energies: np.ndarray
    ordered_pairs: np.ndarray
    starts: np.ndarray


def group_lines(link, tolerance=1e-12):
    """Merge numerically coincident frequencies among the supported transitions."""
    if tolerance < 0:
        raise ValueError("Line grouping tolerance must be nonnegative")
    energies = link.energies.ravel()
    active = np.flatnonzero(link.overlap_squared.ravel() > 0)
    if not active.size:
        raise ValueError("No supported transitions in this link")
    ordered = active[np.argsort(energies[active], kind="stable")]
    sorted_energies = energies[ordered]
    starts = np.r_[0, 1 + np.flatnonzero(np.diff(sorted_energies) > tolerance)]
    return SpectralLines(sorted_energies[starts], ordered, starts)


def band_diagnostics(link, lines, bath, lower_weights, upper_weights):
    """Group the bath's two rate directions using their canonical source weights."""
    rates = reservoir_rates(link, (bath,))
    weights = lower_weights[:, None] * rates.growth + upper_weights[None, :] * rates.loss
    grouped = np.add.reduceat(weights.ravel()[lines.ordered_pairs], lines.starts)
    total = grouped.sum()
    if total <= 0:
        raise ValueError("No reservoir rate weight in this band")
    fractions = grouped / total
    dominant = int(np.argmax(fractions))
    nearby = np.abs(lines.energies - bath.center) <= bath.width
    spacings = []
    if dominant > 0:
        spacings.append(lines.energies[dominant] - lines.energies[dominant - 1])
    if dominant + 1 < len(lines.energies):
        spacings.append(lines.energies[dominant + 1] - lines.energies[dominant])
    spacing = min(spacings) if spacings else None
    peak_fraction = float(fractions[dominant])
    return {
        "center": bath.center,
        "combined_rate": float(total),
        "lines_inside_half_width": int(nearby.sum()),
        "rate_fraction_inside_half_width": float(fractions[nearby].sum()),
        "nearest_line_detuning": float(np.min(np.abs(lines.energies - bath.center))),
        "dominant_line_detuning": float(lines.energies[dominant] - bath.center),
        "dominant_line_fraction": peak_fraction,
        "dominant_line_spacing": float(spacing) if spacing is not None else None,
        "effective_line_count": float(1 / np.dot(fractions, fractions)),
        "dominant_resolved_line": bool(nearby[dominant] and peak_fraction >= 0.5
                                       and (spacing is None or spacing > 2 * bath.width)),
    }
