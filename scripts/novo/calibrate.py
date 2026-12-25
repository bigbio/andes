"""Map a candidate's sequence score to the probability that it is the right peptide.

The map is monotone in the score, so it never reorders candidates; it only attaches a probability.
"""

import bisect

import numpy as np

KNOTS = 64


def fit(scores: np.ndarray, correct: np.ndarray) -> list[tuple[float, float]]:
    """Isotonic fit (pool adjacent violators) of correctness on score, as at most KNOTS (score, probability) pairs."""
    order = np.argsort(scores, kind="stable")
    x = np.asarray(scores, dtype=np.float64)[order]
    y = np.asarray(correct, dtype=np.float64)[order]
    blocks: list[list[float]] = []
    for xi, yi in zip(x, y):
        blocks.append([yi, 1.0, xi])
        while len(blocks) > 1 and blocks[-2][0] / blocks[-2][1] >= blocks[-1][0] / blocks[-1][1]:
            top = blocks.pop()
            low = blocks.pop()
            blocks.append([low[0] + top[0], low[1] + top[1], top[2]])
    knots = [(last, total / count) for total, count, last in blocks]
    if len(knots) > KNOTS:
        keep = np.unique(np.linspace(0, len(knots) - 1, KNOTS).round().astype(int))
        knots = [knots[i] for i in keep]
    return [(float(a), float(b)) for a, b in knots]


def apply(table: list[tuple[float, float]], score: float) -> float:
    """Probability of a score: that of the first knot at or above it, the last one for higher scores."""
    xs = [a for a, _ in table]
    return table[min(bisect.bisect_left(xs, score), len(table) - 1)][1]
