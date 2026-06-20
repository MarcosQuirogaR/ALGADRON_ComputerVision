"""Synthetic push-broom scenes with known abundances, for validation.

The framework is unsupervised and the survey has no field reference data, so the
only place where endmember recovery and abundance error can be measured against a
known truth is a scene we construct ourselves. These generators are built to
avoid the three ways such an experiment is usually made too easy:

* **Circularity.** The spectra used to build a scene are smooth perturbations of
  the reference library, never the library itself, so recovery is scored against
  the spectra actually injected rather than against the same vectors the
  labelling stage matches to.
* **Guaranteed pure pixels.** Abundances are spatially correlated random fields
  rather than independent draws, so pure pixels occur where the scene happens to
  be homogeneous, as in a real mosaic, instead of everywhere by construction.
* **Unrealistic noise.** Noise is drawn from a supplied covariance, so a scene
  can inherit the band-correlated noise structure estimated from the real cube
  instead of being white.

Column-wise multiplicative striping is injected separately: it is the push-broom
artefact the noise-whitening stage exists to suppress, so it is the factor the
ablation varies.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
from scipy import ndimage

from .io import EnviCube


def as_cube(array: np.ndarray, wavelengths: np.ndarray,
            pixel_size: tuple[float, float] = (0.02, 0.02),
            name: str = "synthetic") -> EnviCube:
    """Wrap an in-memory (rows, cols, bands) array in the streaming cube API.

    Lets the synthetic scenes run through exactly the same code path as a real
    mosaic, so the ablation measures the pipeline rather than a reimplementation
    of it.
    """
    n_rows, n_cols, n_bands = array.shape
    return EnviCube(path=Path(name), n_rows=n_rows, n_cols=n_cols,
                    n_bands=n_bands, wavelengths=wavelengths,
                    pixel_size=pixel_size, _memmap=array)


def perturb_spectra(spectra: np.ndarray, wavelengths: np.ndarray,
                    amplitude: float = 0.10, n_modes: int = 3,
                    rng: np.random.Generator | None = None) -> np.ndarray:
    """Apply a smooth multiplicative envelope to each reference spectrum.

    The envelope is a low-order cosine series in wavelength, so it changes the
    overall shape the way pigment concentration and illumination do, without
    introducing narrow features that would make the spectra trivially
    distinguishable.
    """
    rng = np.random.default_rng() if rng is None else rng
    x = (wavelengths - wavelengths.min()) / np.ptp(wavelengths)
    out = np.empty_like(spectra, dtype=np.float64)
    for i in range(spectra.shape[0]):
        envelope = np.zeros_like(x)
        for mode in range(1, n_modes + 1):
            envelope += rng.normal(0.0, 1.0 / mode) * np.cos(np.pi * mode * x)
        envelope /= np.abs(envelope).max() + 1e-12
        out[i] = spectra[i] * (1.0 + amplitude * envelope)
    return np.clip(out, 1e-4, None)


def abundance_field(n_rows: int, n_cols: int, p: int, smoothness: float = 12.0,
                    sharpness: float = 3.0,
                    prevalence: np.ndarray | None = None,
                    rng: np.random.Generator | None = None) -> np.ndarray:
    """Spatially correlated abundance maps on the unit simplex, (rows, cols, p).

    Each class gets a smoothed Gaussian random field; a softmax across classes
    then enforces non-negativity and sum-to-one while preserving the spatial
    structure. `sharpness` controls how close the field comes to pure pixels:
    higher values produce more nearly-pure patches separated by mixed
    transitions, which is the regime a real intertidal mosaic sits in.

    `prevalence` biases how much of the scene each class claims, as a per-class
    log-odds offset. Leaving it uniform makes every class comparably abundant,
    which is the wrong regime for this survey and an actively misleading one: a
    vertex search that looks excellent when all classes are common can still miss
    a class occupying a few per cent of the scene, and the intertidal target
    classes are exactly that rare. Validation that does not include a rare class
    will endorse configurations that lose it.
    """
    rng = np.random.default_rng() if rng is None else rng
    fields = np.empty((n_rows, n_cols, p), dtype=np.float64)
    for j in range(p):
        noise = rng.normal(size=(n_rows, n_cols))
        smoothed = ndimage.gaussian_filter(noise, sigma=smoothness, mode="wrap")
        fields[:, :, j] = smoothed / (smoothed.std() + 1e-12)
    fields *= sharpness
    if prevalence is not None:
        fields = fields + np.asarray(prevalence, dtype=np.float64)[None, None, :]
    fields -= fields.max(axis=2, keepdims=True)
    weights = np.exp(fields)
    return (weights / weights.sum(axis=2, keepdims=True)).astype(np.float32)


def intertidal_prevalence(p: int, rare: tuple[int, ...] = (0, 1, 2, 3),
                          rare_offset: float = -4.0) -> np.ndarray:
    """Log-odds offsets reproducing a mostly-bare flat with sparse vegetation.

    The default suppresses the four vegetation classes relative to the substrate
    and water classes, giving each a few per cent of the scene, which is the
    composition the surveyed mosaics actually have.
    """
    offsets = np.zeros(p, dtype=np.float64)
    for index in rare:
        if index < p:
            offsets[index] = rare_offset
    return offsets


def apply_striping(cube: np.ndarray, amplitude: float, correlation: float = 0.85,
                   rng: np.random.Generator | None = None) -> np.ndarray:
    """Multiply each detector column by a slowly varying gain.

    A push-broom sensor images one across-track line per exposure, so a
    per-detector gain error appears as a fixed vertical stripe in the mosaic that
    is correlated between neighbouring columns. The gain is generated as an AR(1)
    walk across columns to reproduce that correlation, rather than as independent
    per-column noise which would be far easier to average away.
    """
    if amplitude <= 0:
        return cube
    rng = np.random.default_rng() if rng is None else rng
    n_cols = cube.shape[1]
    walk = np.empty(n_cols)
    walk[0] = rng.normal()
    for c in range(1, n_cols):
        walk[c] = correlation * walk[c - 1] + np.sqrt(1 - correlation ** 2) * rng.normal()
    gain = 1.0 + amplitude * walk / (np.abs(walk).max() + 1e-12)
    return cube * gain[None, :, None].astype(cube.dtype)


def add_noise(cube: np.ndarray, snr_db: float,
              noise_cov: np.ndarray | None = None,
              rng: np.random.Generator | None = None) -> np.ndarray:
    """Add noise at a prescribed signal-to-noise ratio.

    With `noise_cov` supplied the noise inherits that covariance structure, so a
    synthetic scene can carry the band-correlated noise measured from the real
    sensor; otherwise the noise is spectrally white.
    """
    rng = np.random.default_rng() if rng is None else rng
    n_rows, n_cols, n_bands = cube.shape
    flat = cube.reshape(-1, n_bands)

    if noise_cov is None:
        noise = rng.normal(size=flat.shape)
    else:
        # Symmetrise and floor the eigenvalues so the factorisation is stable
        # even when the supplied covariance is near-singular.
        cov = 0.5 * (noise_cov + noise_cov.T)
        values, vectors = np.linalg.eigh(cov)
        factor = vectors * np.sqrt(np.clip(values, 0.0, None))
        noise = rng.normal(size=flat.shape) @ factor.T

    signal_power = float(np.mean(flat ** 2))
    noise_power = float(np.mean(noise ** 2))
    scale = np.sqrt(signal_power / (noise_power * 10 ** (snr_db / 10.0)))
    return (flat + scale * noise).reshape(n_rows, n_cols, n_bands).astype(np.float32)


def make_scene(endmembers: np.ndarray, wavelengths: np.ndarray, n_rows: int = 128,
               n_cols: int = 128, snr_db: float = 30.0, striping: float = 0.0,
               noise_cov: np.ndarray | None = None,
               prevalence: np.ndarray | None = None,
               sharpness: float = 3.0,
               seed: int = 0) -> tuple[EnviCube, np.ndarray, np.ndarray]:
    """Build one synthetic scene.

    Returns (cube, true abundances (rows, cols, p), injected endmembers (p, B)).
    The endmembers are perturbed inside this function, so the returned array is
    the ground truth to score recovery against.

    `prevalence` controls how the scene is apportioned between classes; pass
    `intertidal_prevalence(p)` to reproduce a mostly-bare flat with sparse
    vegetation rather than a scene where every class is equally common.
    """
    rng = np.random.default_rng(seed)
    injected = perturb_spectra(endmembers, wavelengths, rng=rng)
    p = injected.shape[0]

    abundances = abundance_field(n_rows, n_cols, p, sharpness=sharpness,
                                 prevalence=prevalence, rng=rng)
    clean = abundances.reshape(-1, p) @ injected
    clean = clean.reshape(n_rows, n_cols, -1).astype(np.float32)

    noisy = add_noise(clean, snr_db, noise_cov=noise_cov, rng=rng)
    noisy = apply_striping(noisy, striping, rng=rng)
    # Reflectance is non-negative; clipping also stops the noise from creating
    # all-zero spectra, which the validity mask would read as no-data.
    noisy = np.clip(noisy, 1e-4, None)
    return as_cube(noisy, wavelengths), abundances, injected.astype(np.float32)
