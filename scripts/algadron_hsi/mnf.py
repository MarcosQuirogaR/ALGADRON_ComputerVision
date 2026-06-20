"""Minimum noise fraction (MNF) transform with streaming statistics.

The data covariance is accumulated in a single pass over row-blocks so that the
memory footprint is O(B^2), independent of scene extent. The transform is the
generalised eigendecomposition of the data covariance with respect to the noise
covariance (Green et al., 1988).

Two noise estimators are available, and the choice is consequential:

* ``shift-difference`` (default) estimates the noise from the difference between
  horizontally adjacent pixels. It assumes the scene is locally smooth relative
  to the sensor noise, and at 2 cm GSD over a patchy intertidal flat that
  assumption plainly fails: adjacent-pixel differences are dominated by real
  surface structure, most severely across algae/sediment boundaries, so
  `Sigma_n` is inflated and carries scene structure.

* ``regression`` estimates the noise of each band as the residual of its
  multiple regression on all remaining bands, which reduces to
  ``1 / diag(inv(Sigma_x))``. It follows Roger & Arnold (1996) and the estimator
  used by HySime (Bioucas-Dias & Nascimento, 2008), needs only the data
  covariance already accumulated here, and makes no spatial assumption at all.

`shift-difference` is the default, but the reason is conditioning rather than
endmember quality, and an earlier version of this note had it backwards. Run
through the consensus chain on Block B, `regression` in fact produces the better
class list: it accepts a brown-macroalgal match at 11.8 degrees that
shift-difference misses entirely (nearest brown 18.4 degrees, rejected), gives 4
accepted library matches against 3, a minimum pairwise angle of 13.5 against
11.4 degrees, and a higher recovery frequency for the green-matching endmember
(0.23 against 0.17). Its reconstruction residual is slightly worse (0.543
against 0.509 at p=7).

What disqualifies it here is the transform itself. Because `Sigma_x = Sigma_s +
Sigma_n` with `Sigma_s` positive semi-definite, every generalised eigenvalue
should satisfy `lambda >= 1`; `regression` puts 266 of 300 eigenvalues below
that floor (smallest 0.609, largest 5.8e5), against 2 of 300 for
shift-difference (smallest 0.982). A spectrum in which 89% of directions imply
more noise than data is not a description of the scene, so endmembers extracted
through it are hard to trust however well they match the library.

Two things follow. The choice of noise estimator is a substantive modelling
decision rather than an implementation detail, so it is exposed and reported
rather than fixed; and neither reconstruction residual nor library agreement
can adjudicate it, because the two estimators disagree about the class list and
neither dominates. Resolving it needs a validation target this acquisition does
not supply.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy import linalg

from .io import EnviCube

NOISE_ESTIMATORS = ("regression", "shift-difference")


@dataclass
class MnfModel:
    """A fitted MNF transform."""

    eigenvalues: np.ndarray   # (B,) generalised eigenvalues, descending (∝ SNR)
    eigenvectors: np.ndarray  # (B, B) columns are MNF basis vectors
    mean: np.ndarray          # (B,) data mean used for centring
    n_pixels: int
    noise_estimator: str = "shift-difference"
    # (B, B) estimated noise covariance. Retained so that synthetic validation
    # scenes can be given the noise structure measured from a real acquisition
    # rather than white noise.
    noise_covariance: np.ndarray | None = None

    def snr_ratio(self) -> np.ndarray:
        """Cumulative fraction of SNR-ordered information vs. retained components."""
        positive = np.clip(self.eigenvalues, 0.0, None)
        return np.cumsum(positive) / positive.sum()

    def suggest_k(self, snr_floor: float = 1.5, k_min: int = 8,
                  k_max: int = 40) -> int:
        """Retained dimensionality from the noise-equalised eigenvalue floor.

        In the MNF domain the noise is whitened to unit variance, so a
        generalised eigenvalue near 1 marks a component whose signal no longer
        exceeds the noise. Every component whose eigenvalue exceeds `snr_floor`
        is retained, clamped to [`k_min`, `k_max`] so that the signal subspace is
        never smaller than the number of endmembers nor inflated by the noise
        tail.

        The floor and both clamps are reported alongside k wherever k is quoted:
        they are part of the method, not incidental defaults, and a k that sits
        at a clamp is a k chosen by the clamp rather than by the data.
        """
        ev = np.clip(self.eigenvalues, 0.0, None)
        k = int((ev > snr_floor).sum())
        return int(np.clip(k, k_min, k_max))

    def k_is_clamped(self, snr_floor: float = 1.5, k_min: int = 8,
                     k_max: int = 40) -> bool:
        """Whether `suggest_k` was decided by a clamp rather than by the floor."""
        ev = np.clip(self.eigenvalues, 0.0, None)
        return not (k_min <= int((ev > snr_floor).sum()) <= k_max)

    def transform(self, spectra: np.ndarray, k: int) -> np.ndarray:
        """Project centred spectra (m, B) onto the first k MNF components -> (m, k)."""
        return (spectra - self.mean) @ self.eigenvectors[:, :k]

    def inverse_transform(self, scores: np.ndarray, k: int) -> np.ndarray:
        """Map MNF scores (m, k) back to reflectance space -> (m, B)."""
        inverse = np.linalg.inv(self.eigenvectors)[:k, :]
        return scores @ inverse + self.mean

    def denoise(self, spectra: np.ndarray, k: int) -> np.ndarray:
        """Round-trip spectra through the leading k MNF components.

        Projecting onto the signal subspace and back reconstructs each spectrum
        from its SNR-ordered structure alone, discarding the noise-dominated
        tail. Endmembers taken as individual scene pixels are single noisy
        observations; denoising them here is what lets the noise whitening reach
        the unmixing rather than stopping at the vertex search.
        """
        return self.inverse_transform(self.transform(spectra, k), k).astype(np.float32)

    def save(self, path: str | Path) -> None:
        """Persist the fitted transform so later stages need not refit it."""
        arrays = dict(
            eigenvalues=self.eigenvalues,
            eigenvectors=self.eigenvectors,
            mean=self.mean,
            n_pixels=np.array(self.n_pixels),
            noise_estimator=np.array(self.noise_estimator),
        )
        if self.noise_covariance is not None:
            arrays["noise_covariance"] = self.noise_covariance
        np.savez_compressed(path, **arrays)

    @classmethod
    def load(cls, path: str | Path) -> "MnfModel":
        """Load a transform written by `save`."""
        with np.load(path, allow_pickle=False) as payload:
            return cls(
                eigenvalues=payload["eigenvalues"],
                eigenvectors=payload["eigenvectors"],
                mean=payload["mean"],
                n_pixels=int(payload["n_pixels"]),
                noise_estimator=str(payload["noise_estimator"]),
                noise_covariance=(payload["noise_covariance"]
                                  if "noise_covariance" in payload.files else None),
            )


class _CovarianceAccumulator:
    """Streaming accumulator for a mean and scatter matrix."""

    def __init__(self, n_bands: int):
        self.n = 0
        self._sum = np.zeros(n_bands, dtype=np.float64)
        self._scatter = np.zeros((n_bands, n_bands), dtype=np.float64)

    def update(self, x: np.ndarray) -> None:
        self.n += x.shape[0]
        self._sum += x.sum(axis=0)
        self._scatter += x.T @ x

    def mean(self) -> np.ndarray:
        return self._sum / max(self.n, 1)

    def covariance(self) -> np.ndarray:
        mu = self.mean()
        cov = self._scatter / max(self.n, 1) - np.outer(mu, mu)
        return 0.5 * (cov + cov.T)  # symmetrise against round-off


def _regression_noise(sigma_x: np.ndarray, ridge: float) -> np.ndarray:
    """Noise covariance from per-band regression residuals.

    The residual variance of band i regressed on every other band is the inverse
    of the i-th diagonal entry of the precision matrix, so the whole estimate
    costs one B x B inversion of the data covariance and needs no second pass and
    no spatial-smoothness assumption.
    """
    n_bands = sigma_x.shape[0]
    stabilised = sigma_x + ridge * np.trace(sigma_x) / n_bands * np.eye(n_bands)
    precision = np.linalg.inv(stabilised)
    residual_var = 1.0 / np.clip(np.diag(precision), 1e-30, None)
    return np.diag(residual_var)


def fit_mnf(cube: EnviCube, block_rows: int | None = None, ridge: float = 1e-6,
            noise_estimator: str = "shift-difference") -> MnfModel:
    """Estimate the MNF transform from a cube in a single streaming pass."""
    if noise_estimator not in NOISE_ESTIMATORS:
        raise ValueError(f"noise_estimator must be one of {NOISE_ESTIMATORS}, "
                         f"got {noise_estimator!r}")

    data_acc = _CovarianceAccumulator(cube.n_bands)
    noise_acc = (_CovarianceAccumulator(cube.n_bands)
                 if noise_estimator == "shift-difference" else None)

    for _, block in cube.iter_blocks(block_rows):
        # block is (block_rows*n_cols, n_bands) row-major over (row, col).
        mask = cube.valid_mask(block)
        valid = block[mask]
        if valid.shape[0] < 2:
            continue
        data_acc.update(valid.astype(np.float64))

        if noise_acc is None:
            continue
        # Shift-difference noise: difference between horizontally adjacent pixels.
        grid = block.reshape(-1, cube.n_cols, cube.n_bands)
        diff = grid[:, 1:, :] - grid[:, :-1, :]
        diff = diff.reshape(-1, cube.n_bands)
        pair_valid = (mask.reshape(-1, cube.n_cols)[:, 1:]
                      & mask.reshape(-1, cube.n_cols)[:, :-1]).reshape(-1)
        diff = diff[pair_valid]
        if diff.shape[0] > 0:
            # Accumulate the raw differences; their scatter E[d d^T] is the
            # (doubled) noise covariance, undone by the 0.5 factor below.
            noise_acc.update(diff.astype(np.float64))

    sigma_x = data_acc.covariance()

    if noise_estimator == "regression":
        sigma_n = _regression_noise(sigma_x, ridge)
    else:
        # Noise scatter is already mean-~zero; halve to undo the differencing variance.
        sigma_n = 0.5 * (noise_acc._scatter / max(noise_acc.n, 1))
        sigma_n = 0.5 * (sigma_n + sigma_n.T)
    sigma_n += ridge * np.trace(sigma_n) / cube.n_bands * np.eye(cube.n_bands)

    # Generalised eigenproblem: sigma_x v = lambda sigma_n v.
    eigenvalues, eigenvectors = linalg.eigh(sigma_x, sigma_n)
    order = np.argsort(eigenvalues)[::-1]
    eigenvalues = eigenvalues[order]
    eigenvectors = eigenvectors[:, order]

    return MnfModel(
        eigenvalues=eigenvalues,
        eigenvectors=eigenvectors,
        mean=data_acc.mean().astype(np.float32),
        n_pixels=data_acc.n,
        noise_estimator=noise_estimator,
        noise_covariance=sigma_n.astype(np.float32),
    )


def model_path(out_dir: str | Path, cube: EnviCube) -> Path:
    """Cache location of the fitted transform for a given scene.

    Keyed by the scene, not just the output directory, so that running a second
    scene into a directory that already holds a cached model cannot silently
    reuse the wrong transform.
    """
    return Path(out_dir) / f"mnf_model_{cube.scene_key}.npz"


def load_or_fit_mnf(cube: EnviCube, out_dir: str | Path, block_rows: int | None = None,
                    ridge: float = 1e-6, noise_estimator: str = "shift-difference",
                    refit: bool = False) -> MnfModel:
    """Load this scene's cached MNF transform, fitting and caching it if absent.

    Fitting streams the whole cube, so refitting it once per stage would traverse
    the mosaic several times over for a result that cannot change. The transform
    is deterministic, so the cached model is identical to a refit.
    """
    path = model_path(out_dir, cube)
    if not refit and path.exists():
        model = MnfModel.load(path)
        if model.noise_estimator == noise_estimator:
            print(f"[mnf] loaded cached transform from {path.name}")
            return model
        print(f"[mnf] cached transform used '{model.noise_estimator}' noise; refitting")
    model = fit_mnf(cube, block_rows=block_rows, ridge=ridge,
                    noise_estimator=noise_estimator)
    path.parent.mkdir(parents=True, exist_ok=True)
    model.save(path)
    print(f"[mnf] fitted and cached transform to {path.name}")
    return model
