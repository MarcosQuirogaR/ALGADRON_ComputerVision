"""Spectral distance measures for labelling and separability decisions.

The spectral angle over the full VNIR range is the conventional choice, but it is
a poor discriminator between macroalgal functional groups. The angle is an inner
product over all bands, so it is dominated by the region of greatest magnitude,
and for every photosynthetic surface that region is the near-infrared plateau,
which green, brown and red algae and seagrass all share. Their diagnostic
differences (the fucoxanthin depression across 450-540 nm, the phycoerythrin
features, the depth of the chlorophyll trough) sit in the low-reflectance visible
region and contribute almost nothing to the full-range angle.

Measured on the reference library, the four vegetation classes lie within 2.6-6.9
degrees of one another under the full-VNIR angle, with green and brown separated
by 2.6 degrees. Restricting the comparison to the visible region and comparing
first derivatives, which measures the shape of the absorption features rather
than the brightness of the plateau, separates the same pair by 20 degrees.

`vnir` is retained as the conventional baseline so the choice can be ablated
rather than asserted.
"""

from __future__ import annotations

import numpy as np
from scipy.ndimage import gaussian_filter1d

METRICS = ("vnir", "visible", "derivative", "visible-derivative")

# Region carrying the accessory-pigment absorption features. The lower bound sits
# above the noisy coastal-blue end of the sensor; the upper bound is the red-edge
# inflection, beyond which the shared NIR plateau begins.
VISIBLE_RANGE = (400.0, 700.0)

# Spectral smoothing applied before differentiating, in bands (about 17 nm at the
# sensor's 2.1 nm sampling). Scene endmembers carry per-band sensor noise while
# the reference library is a linear interpolation through 25 tabulated points,
# whose derivative is a staircase; differentiating either directly measures those
# artefacts rather than pigment features. Smoothing is applied only for the
# derivative metrics: it is not needed by the others, and applying it to `vnir`
# would stop that metric reproducing the conventional spectral angle it exists to
# serve as a baseline for.
SMOOTHING_BANDS = 8.0


def _prepare(spectra: np.ndarray, wavelengths: np.ndarray, metric: str,
             smoothing: float = SMOOTHING_BANDS) -> np.ndarray:
    """Map spectra into the space in which the angle is measured."""
    if metric not in METRICS:
        raise ValueError(f"metric must be one of {METRICS}, got {metric!r}")

    values = np.atleast_2d(np.asarray(spectra, dtype=np.float64))
    if metric in ("visible", "visible-derivative"):
        band_mask = ((wavelengths >= VISIBLE_RANGE[0])
                     & (wavelengths <= VISIBLE_RANGE[1]))
        values = values[:, band_mask]
    if metric in ("derivative", "visible-derivative"):
        if smoothing > 0:
            values = gaussian_filter1d(values, smoothing, axis=1, mode="nearest")
        values = np.diff(values, axis=1)
    return values


def spectral_angle_matrix(a: np.ndarray, b: np.ndarray, wavelengths: np.ndarray,
                          metric: str = "visible") -> np.ndarray:
    """Pairwise spectral angle (degrees) between two sets of spectra."""
    left = _prepare(a, wavelengths, metric)
    right = _prepare(b, wavelengths, metric)
    left = left / (np.linalg.norm(left, axis=1, keepdims=True) + 1e-12)
    right = right / (np.linalg.norm(right, axis=1, keepdims=True) + 1e-12)
    return np.degrees(np.arccos(np.clip(left @ right.T, -1.0, 1.0)))


def pairwise_angles(spectra: np.ndarray, wavelengths: np.ndarray,
                    metric: str = "visible") -> np.ndarray:
    """Pairwise spectral angle (degrees) within one set of spectra."""
    return spectral_angle_matrix(spectra, spectra, wavelengths, metric)


def min_pairwise_angle(spectra: np.ndarray, wavelengths: np.ndarray,
                       metric: str = "visible") -> np.ndarray:
    """Per-spectrum angle to its nearest neighbour, in degrees.

    With fewer than two spectra there is no neighbour to measure to, and
    separability is undefined rather than infinite; returns NaN in that case; a
    caller that treats NaN as "separable" (e.g. `NaN > threshold`, which is
    always False in NumPy) will correctly refuse to admit the class rather than
    reading the absence of a comparison as an infinitely wide one.
    """
    n = spectra.shape[0]
    if n < 2:
        return np.full(n, np.nan)
    angles = pairwise_angles(spectra, wavelengths, metric)
    return (angles + np.eye(n) * 1e9).min(axis=1)
