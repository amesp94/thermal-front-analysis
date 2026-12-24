"""Local and time-averaged Morlet spectra of daily gradient magnitude."""

import numpy as np
import pycwt as wavelet


def spectrum(gm):
    """Compute both Morlet spectra for one daily GM series.

    Return periods (days), local power, local power / 95% threshold,
    cone of influence (days), global power and a global 95% significance mask.
    """
    x = np.array(gm, copy=True)
    for k in np.flatnonzero(np.isnan(x)):
        x[k] = np.nanmean(x[max(0, k - 3):k + 4])

    t = np.arange(len(x)) - 1
    x = x - np.polyval(np.polyfit(t, x, 1), t)
    x = (x - x.mean()) / x.std()
    mother = wavelet.Morlet(6)
    alpha, _, _ = wavelet.ar1(x)
    dt, dj, s0 = 1, 1 / 12, 2
    wave, scales, freqs, coi, _, _ = wavelet.cwt(x, dt, dj, s0, -1, mother)
    power = np.abs(wave) ** 2
    period = 1 / freqs

    local_limit, _ = wavelet.significance(
        1.0, dt, scales, 0, alpha, significance_level=0.95, wavelet=mother
    )
    sig95 = power / local_limit[:, None]

    variance = x.std() ** 2
    global_limit, _ = wavelet.significance(
        variance, dt, scales, 1, alpha, significance_level=0.95,
        dof=len(x) - scales, wavelet=mother
    )
    global_power = variance * power.mean(axis=1)
    global_sig95 = global_power > global_limit
    return period, power, sig95, coi, global_power, global_sig95
