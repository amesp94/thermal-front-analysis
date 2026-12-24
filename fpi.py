"""Front Probability Index from daily gradient magnitudes (°C/km)."""

import numpy as np


def fpi(gm, threshold=0.05):
    """Supply gm[lon, lat, time] for one preselected depth and period.
    Return FPI (%) and the number of valid observations at each grid cell.
    """
    valid = np.isfinite(gm)
    counts = np.sum(valid, axis=-1, dtype=np.float32)
    fronts = np.sum(valid & (gm >= threshold), axis=-1, dtype=np.float32)
    ratio = np.full_like(fronts, np.nan)
    np.divide(fronts, counts, out=ratio, where=counts > 0)
    return 100 * ratio, counts
