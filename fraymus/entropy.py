"""Fibonacci vacuum-channel counts and their logarithms."""

from math import log
from operator import index


def fibonacci(rank):
    """Return F_rank as an integer, with F_0=0 and F_1=1."""
    rank = index(rank)
    if rank < 0:
        raise ValueError("Fibonacci rank must be nonnegative")
    current, following = 0, 1
    for bit in bin(rank)[2:]:
        doubled = current * (2 * following - current)
        successor = current**2 + following**2
        if bit == "0":
            current, following = doubled, successor
        else:
            current, following = successor, doubled + successor
    return current


def vacuum_channels(cells):
    """Count vacuum channels of cells identical tau anyons."""
    cells = index(cells)
    return 1 if cells == 0 else fibonacci(cells - 1)


def vacuum_entropy(cells):
    """Return ln of the exact vacuum-channel count in nats."""
    channels = vacuum_channels(cells)
    if channels == 0:
        raise ValueError("A single tau anyon has no vacuum channel")
    return log(channels)


def vacuum_entropies(stop):
    """Yield entropies for consecutive cell counts from 2 through stop - 1."""
    current, following = 1, 1
    for _ in range(2, stop):
        yield log(current)
        current, following = following, current + following
