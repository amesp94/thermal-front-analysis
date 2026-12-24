"""Horizontal thermal gradients."""

import numpy as np
from scipy.ndimage import correlate


def thermal_gradient(temperature, lon, lat):
    """Input: temperature[lon, lat] in °C (NaN for missing data) and
    1-D coordinates in degrees. Apply separately to each day and depth.
    Return eastward and northward components, magnitude (°C/km) and
    direction (degrees counterclockwise from east).
    """
    kx = np.array([[-1, -2, -1], [0, 0, 0], [1, 2, 1]]) / 8.0
    ky = kx.T
    lam = np.unwrap(np.deg2rad(np.asarray(lon, dtype=float)))[:, None]
    phi = np.deg2rad(np.asarray(lat, dtype=float))[None, :]

    # WGS84 grid spacing using the same stencil as the temperature field.
    a, f = 6378.137, 1 / 298.257223563
    e2 = f * (2 - f)
    w = np.sqrt(1 - e2 * np.sin(phi) ** 2)
    dx = correlate(lam, kx, mode="nearest") * (a / w * np.cos(phi))
    dy = correlate(phi, ky, mode="nearest") * (a * (1 - e2) / w**3)

    padded = np.pad(np.asarray(temperature, dtype=float), 1, mode="constant")
    windows = np.lib.stride_tricks.sliding_window_view(padded, (3, 3))
    field = np.median(windows, axis=(-2, -1))
    field[field == 0] = np.nan
    gx = correlate(field, kx, mode="nearest") / dx
    gy = correlate(field, ky, mode="nearest") / dy
    return gx, gy, np.hypot(gx, gy), np.degrees(np.arctan2(gy, gx))
