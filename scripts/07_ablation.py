"""Synthetic validation and the noise-whitening ablation.

The framework's central claim is that ordering components by signal-to-noise
ratio rather than by variance stabilises endmember geometry under the striping
and band-dependent noise of a push-broom sensor. On a real scene that claim
cannot be tested, because the true endmembers are unknown. Here scenes are built
from perturbed reference spectra with known abundances, degraded with noise drawn
from the covariance measured on the real acquisition and with correlated
column-wise striping, and the chain is run in four configurations:

    none          vertex search on raw reflectance, no transform
    pca           vertex search in a variance-ordered subspace
    mnf-raw       vertex search in the MNF subspace, raw vertex pixels as
                  endmembers (the configuration before this revision)
    mnf-denoised  vertex search in the MNF subspace, endmembers reconstructed
                  from the retained components
    mnf-stratified  as mnf-denoised, but the search is split between an
                  NDVI-vegetated and a bare stratum before extraction, as used
                  in the reported pipeline (Section 2.7)

Outputs the endmember-recovery and abundance-error curves that quantify what each
stage contributes, and the calibration curve that sets the separability gate.

Usage:
    uv run python 07_ablation.py --output-dir ../mdpi-report/figures
"""

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import linear_sum_assignment

sys.path.insert(0, str(Path(__file__).resolve().parent))
from algadron_hsi.labeling import load_references
from algadron_hsi.mnf import MnfModel, fit_mnf
from algadron_hsi.perf import stage_timer
from algadron_hsi.consensus import _stratified_vca as stratified_vca
from algadron_hsi.synthetic import intertidal_prevalence, make_scene
from algadron_hsi.unmixing import fcls, spectral_angles, vca
from algadron_hsi import viz

ARMS = ("none", "pca", "mnf-raw", "mnf-denoised", "mnf-stratified")
ARM_COLORS = {"none": "#9467bd", "pca": "#ff7f0e", "mnf-raw": "#1f77b4",
              "mnf-denoised": "#2ca02c", "mnf-stratified": "#d62728"}
ARM_LABELS = {"none": "no transform", "pca": "PCA subspace",
              "mnf-raw": "MNF, raw endmembers",
              "mnf-denoised": "MNF, denoised endmembers",
              "mnf-stratified": "MNF, denoised, index-stratified"}

# Vertices reserved for the vegetated stratum in the mnf-stratified arm; matches
# the --p-vegetated default of 04_endmembers.py.
_P_VEGETATED = 2


def _sad_matrix(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Pairwise spectral angle (degrees) between two sets of spectra."""
    an = a / (np.linalg.norm(a, axis=1, keepdims=True) + 1e-12)
    bn = b / (np.linalg.norm(b, axis=1, keepdims=True) + 1e-12)
    return np.degrees(np.arccos(np.clip(an @ bn.T, -1.0, 1.0)))


def _pca_subspace(pixels: np.ndarray, k: int) -> tuple[np.ndarray, np.ndarray]:
    """Mean and leading k variance-ordered eigenvectors."""
    mean = pixels.mean(axis=0)
    centred = pixels - mean
    cov = centred.T @ centred / max(centred.shape[0] - 1, 1)
    values, vectors = np.linalg.eigh(cov)
    return mean, vectors[:, np.argsort(values)[::-1][:k]]


def run_arm(arm: str, cube, pixels: np.ndarray, k: int, p: int,
            wavelengths: np.ndarray, seed: int = 0) -> np.ndarray:
    """Extract p endmembers from `pixels` under one ablation configuration."""
    if arm == "none":
        indices, _ = vca(pixels, p, seed=seed)
        return pixels[indices]
    if arm == "pca":
        mean, basis = _pca_subspace(pixels, k)
        indices, _ = vca((pixels - mean) @ basis, p, seed=seed)
        return pixels[indices]

    # shift-difference is the noise estimator the deployed pipeline actually
    # uses (Section 2.4): on the real acquisition it is the one that keeps the
    # rare vegetated endmember recoverable, while the theoretically preferable
    # regression estimator was found to lose it. Testing the MNF arms under
    # regression here would ablate a noise estimator the paper does not use.
    model = fit_mnf(cube, noise_estimator="shift-difference")
    scores = model.transform(pixels, k)
    if arm == "mnf-stratified":
        i_nir = int(np.argmin(np.abs(wavelengths - 800.0)))
        i_red = int(np.argmin(np.abs(wavelengths - 670.0)))
        ndvi = ((pixels[:, i_nir] - pixels[:, i_red])
                / (pixels[:, i_nir] + pixels[:, i_red] + 1e-9))
        indices = stratified_vca(scores, ndvi >= 0.25, p, _P_VEGETATED, seed=seed)
        return model.denoise(pixels[indices], k)
    indices, _ = vca(scores, p, seed=seed)
    if arm == "mnf-raw":
        return pixels[indices]
    return model.denoise(pixels[indices], k)


def score(recovered: np.ndarray, truth: np.ndarray, pixels: np.ndarray,
          true_abundance: np.ndarray) -> tuple[float, float]:
    """Mean recovery SAD (deg) and abundance RMSE against the injected truth.

    The recovered endmembers come out in arbitrary geometric order, so they are
    matched one-to-one to the injected spectra by minimum total angle before
    either metric is computed.
    """
    cost = _sad_matrix(recovered, truth)
    rows, cols = linear_sum_assignment(cost)
    mean_sad = float(cost[rows, cols].mean())

    estimated = fcls(pixels, recovered)[:, rows]
    rmse = float(np.sqrt(np.mean((estimated - true_abundance[:, cols]) ** 2)))
    return mean_sad, rmse


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", default="../mdpi-report/figures")
    parser.add_argument("--noise-from", default="",
                        help="path to an mnf_model_*.npz whose noise covariance "
                             "the synthetic scenes should inherit")
    parser.add_argument("--size", type=int, default=128)
    parser.add_argument("--repeats", type=int, default=10)
    parser.add_argument("--n-endmembers", type=int, default=7)
    parser.add_argument("--snr", type=float, nargs="+",
                        default=[10, 20, 30, 40, 50])
    parser.add_argument("--striping", type=float, nargs="+",
                        default=[0.0, 0.01, 0.03])
    args = parser.parse_args()

    viz.use_paper_style()
    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    p = args.n_endmembers

    wavelengths = np.linspace(370.49, 1006.7, 300)
    _, references = load_references(wavelengths)
    # Classes are not equally common on the surveyed flat: emergent macroalgae
    # cover a few per cent of a mostly-bare surface. Sampling abundances
    # uniformly across classes instead would guarantee pure pixels of every
    # class in every replicate and make the vertex search look reliable when it
    # is not; this prevalence reproduces the composition the real acquisition
    # actually presents to it.
    prevalence = intertidal_prevalence(p)

    noise_cov = None
    if args.noise_from:
        model = MnfModel.load(args.noise_from)
        noise_cov = model.noise_covariance
        if noise_cov is not None:
            print(f"[07] inheriting noise covariance from "
                  f"{Path(args.noise_from).name} ({model.noise_estimator})")
    if noise_cov is None:
        print("[07] no measured noise covariance supplied; using white noise")

    rows: list[dict] = []
    with stage_timer("07_ablation", out, "synthetic"):
        total = len(args.snr) * len(args.striping) * args.repeats * len(ARMS)
        done = 0
        for striping in args.striping:
            for snr in args.snr:
                for rep in range(args.repeats):
                    seed = 1000 * rep + int(snr)
                    cube, abundance, injected = make_scene(
                        references, wavelengths, n_rows=args.size,
                        n_cols=args.size, snr_db=snr, striping=striping,
                        noise_cov=noise_cov, prevalence=prevalence, seed=seed)
                    # Sample spectra and their known abundances through the same
                    # index set, so every scored pixel has its own ground truth.
                    flat = np.asarray(cube._memmap).reshape(-1, cube.n_bands)
                    take = min(20_000, flat.shape[0])
                    idx = np.random.default_rng(seed).choice(
                        flat.shape[0], size=take, replace=False)
                    pixels = flat[idx]
                    truth = abundance.reshape(-1, p)[idx]

                    k = max(8, p + 1)
                    for arm in ARMS:
                        recovered = run_arm(arm, cube, pixels, k, p, wavelengths,
                                            seed=seed)
                        sad, rmse = score(recovered, injected, pixels, truth)
                        angles = spectral_angles(recovered)
                        min_angle = float((angles + np.eye(p) * 1e9).min())
                        rows.append(dict(arm=arm, snr_db=snr, striping=striping,
                                         repeat=rep, mean_sad_deg=sad,
                                         abundance_rmse=rmse,
                                         min_pair_angle_deg=min_angle))
                        done += 1
                    print(f"[07] {done}/{total} runs "
                          f"(striping {striping:.0%}, SNR {snr:g} dB, rep {rep})",
                          flush=True)

    with open(out / "table07_ablation.csv", "w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)

    # ── Recovery SAD and abundance RMSE vs SNR, panelled by striping ─────────
    def aggregate(field: str, arm: str, striping: float):
        xs, means, sds = [], [], []
        for snr in args.snr:
            vals = [r[field] for r in rows
                    if r["arm"] == arm and r["snr_db"] == snr
                    and r["striping"] == striping]
            if vals:
                xs.append(snr)
                means.append(np.mean(vals))
                sds.append(np.std(vals))
        return np.array(xs), np.array(means), np.array(sds)

    for field, ylabel, fname in (
            ("mean_sad_deg", "mean endmember recovery SAD (deg)", "fig09_ablation_sad.png"),
            ("abundance_rmse", "abundance RMSE", "fig09b_ablation_rmse.png")):
        fig, axes = plt.subplots(1, len(args.striping),
                                 figsize=(4.2 * len(args.striping), 3.6),
                                 sharey=True)
        axes = np.atleast_1d(axes)
        for ax, striping in zip(axes, args.striping):
            for arm in ARMS:
                xs, means, sds = aggregate(field, arm, striping)
                ax.plot(xs, means, "o-", color=ARM_COLORS[arm], label=ARM_LABELS[arm])
                ax.fill_between(xs, means - sds, means + sds,
                                color=ARM_COLORS[arm], alpha=0.15)
            ax.set_title(f"striping {striping:.0%}")
            ax.set_xlabel("SNR (dB)")
        axes[0].set_ylabel(ylabel)
        axes[-1].legend(frameon=False, fontsize=7)
        viz.save(fig, out / fname)

    # ── Console summary of the headline ablation contrast ────────────────────
    print("\n[07] mean recovery SAD (deg) by arm and striping, averaged over SNR:")
    for arm in ARMS:
        cells = []
        for striping in args.striping:
            vals = [r["mean_sad_deg"] for r in rows
                    if r["arm"] == arm and r["striping"] == striping]
            cells.append(f"{striping:.0%}: {np.mean(vals):6.2f}")
        print(f"    {ARM_LABELS[arm]:<28s} " + "   ".join(cells))

    print(f"\n[07] ablation table and figures written to {out}")


if __name__ == "__main__":
    main()
