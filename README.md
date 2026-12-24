# Thermal Front Analysis

These Python functions support a manuscript currently under peer review.

- `gradients.py` computes horizontal temperature gradient components, magnitude (°C/km) and direction using Sobel kernels and local WGS84 grid spacing.
- `fpi.py` returns the Front Probability Index (%) and valid observation count per grid cell at one depth.
- `relative_frequency.py` returns each depth’s share (%) of all frontal detections for one threshold.
- `wavelets.py` returns local and global Morlet spectra for all computed periods, 95% significance results and the cone of influence.

Select the study period before calling `fpi`, `relative_frequency` or `spectrum`. See [requirements.txt](requirements.txt) for Python and package versions.

## Citation

If you use this code or a modified version in your research, cite the associated paper once it is published. The reference will be added to [CITATION.cff](CITATION.cff).

## License

Licensed under the [GNU General Public License v3.0](LICENSE).
