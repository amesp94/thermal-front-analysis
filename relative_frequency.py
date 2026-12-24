"""Vertical distribution of frontal detections."""

import numpy as np


def relative_frequency(gm, threshold=0.05):
    """Return each depth's percentage of all frontal detections.

    Supply gm[lon, lat, depth, time] in °C/km for the selected depths and period.
    The denominator includes all supplied depths at the same threshold.
    """
    counts = np.count_nonzero(gm >= threshold, axis=(0, 1, 3))
    total = counts.sum()
    return 100.0 * counts / total if total else np.full(counts.shape, np.nan)
