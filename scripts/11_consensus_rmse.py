"""Does stratification still cost abundance accuracy once consensus is held fixed?

Section 3.7's ablation (07_ablation.py) scores five configurations on synthetic
scenes, and finds the stratified arm has the joint-worst abundance RMSE of the
five. That comparison is not apples to apples with what the survey actually
deploys: every ablation arm, including "mnf-stratified", is a *single* vertex
search per scene, while the reported pipeline extracts by a 30-replicate
consensus (09_stratification.py already makes this same point about the
separability-gate calibration in Section 3.7.1). It is possible that averaging
over replicates -- which Section 3.8 shows removes per-pixel noise well enough
to take the endmembers from a 2.3-degree minimum pairwise angle to 11.4 -- also
recovers some of the abundance accuracy the single-run comparison finds
stratification costs, in which case the ablation's abundance conclusion would
be an artefact of comparing consensus against single-run rather than of
stratification itself.

This script re-runs the same blind vs. stratified contrast as
09_stratification.py -- full 30-replicate consensus, identical resamples, real
measured noise -- but scores abundance RMSE against the known synthetic
truth instead of (in addition to) rare-class recovery frequency, so the
stratification-specific cost the paper reports can be checked under the actual
deployed extraction mechanism rather than under the single-run proxy the
ablation uses.

Usage:
    uv run python 11_consensus_rmse.py --noise-from ../mdpi-report/figures/mnf_model_Zona_Captura_27-44_mosaic.npz
"""

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import linear_sum_assignment
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
from algadron_hsi.consensus import consensus_endmembers
from algadron_hsi.labeling import load_references
from algadron_hsi.mnf import MnfModel, fit_mnf
from algadron_hsi.perf import stage_timer
from algadron_hsi.synthetic import intertidal_prevalence, make_scene
from algadron_hsi.unmixing import fcls
from algadron_hsi import viz


def _sad_matrix(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    an = a / (np.linalg.norm(a, axis=1, keepdims=True) + 1e-12)
    bn = b / (np.linalg.norm(b, axis=1, keepdims=True) + 1e-12)
    return np.degrees(np.arccos(np.clip(an @ bn.T, -1.0, 1.0)))


def score(recovered: np.ndarray, truth: np.ndarray, pixels: np.ndarray,
          true_abundance: np.ndarray) -> tuple[float, float]:
    """Mean recovery SAD (deg) and abundance RMSE, matched one-to-one by angle.

    Identical scoring to 07_ablation.py's `score`, so the two are comparable.
    When `recovered` has fewer than `truth.shape[0]` rows (the consensus
    collapsed to fewer clusters than requested), the unmatched truth columns are
    dropped from both sides rather than scored against nothing.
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
    parser.add_argument("--noise-from", default="")
    parser.add_argument("--size", type=int, default=128)
    parser.add_argument("--scenes", type=int, default=20)
    parser.add_argument("--replicates", type=int, default=30)
    parser.add_argument("--n-endmembers", type=int, default=7)
    parser.add_argument("--snr", type=float, default=30.0)
    parser.add_argument("--striping", type=float, default=0.01)
    args = parser.parse_args()

    viz.use_paper_style()
    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    p = args.n_endmembers

    wavelengths = np.linspace(370.49, 1006.7, 300)
    _, references = load_references(wavelengths)
    prevalence = intertidal_prevalence(p)

    noise_cov = None
    if args.noise_from:
        noise_cov = MnfModel.load(args.noise_from).noise_covariance
    print(f"[11] noise covariance: "
          f"{'measured' if noise_cov is not None else 'white'}")

    rows: list[dict] = []
    with stage_timer("11_consensus_rmse", out, "synthetic"):
        for scene in range(args.scenes):
            seed = 5000 + scene
            cube, abundance, injected = make_scene(
                references, wavelengths, n_rows=args.size, n_cols=args.size,
                snr_db=args.snr, striping=args.striping, noise_cov=noise_cov,
                prevalence=prevalence, seed=seed)

            flat = np.asarray(cube._memmap).reshape(-1, cube.n_bands)
            take = min(20_000, flat.shape[0])
            idx = np.random.default_rng(seed).choice(flat.shape[0], size=take,
                                                      replace=False)
            pixels = flat[idx]
            truth_abundance = abundance.reshape(-1, p)[idx]

            model = fit_mnf(cube, noise_estimator="shift-difference")
            k = max(model.suggest_k(), p + 1)

            for stratified in (False, True):
                consensus = consensus_endmembers(
                    cube, model, k, p, n_replicates=args.replicates,
                    stratified=stratified, seed=seed)
                n_recovered = consensus.endmembers.shape[0]
                if n_recovered < p:
                    # Collapsed clusters: match against the p closest injected
                    # spectra only, so a scene that returns fewer consensus
                    # endmembers than requested is scored on what it did
                    # recover rather than penalised twice for the shortfall
                    # (once for the collapse itself, once again for RMSE on
                    # phantom columns).
                    trunc_cost = _sad_matrix(consensus.endmembers, injected)
                    _, cols = linear_sum_assignment(trunc_cost)
                    truth_sub = injected[cols]
                    truth_ab_sub = truth_abundance[:, cols]
                else:
                    truth_sub = injected
                    truth_ab_sub = truth_abundance
                sad, rmse = score(consensus.endmembers, truth_sub, pixels,
                                  truth_ab_sub)
                rows.append(dict(scene=scene,
                                 arm="stratified" if stratified else "blind",
                                 n_recovered=n_recovered, mean_sad_deg=sad,
                                 abundance_rmse=rmse))
                print(f"[11] scene {scene:2d} "
                      f"{'stratified' if stratified else 'blind     '}: "
                      f"n_recovered={n_recovered}, SAD={sad:.2f} deg, "
                      f"RMSE={rmse:.4f}", flush=True)

    with open(out / "table11_consensus_rmse.csv", "w", newline="",
              encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)

    fig, axes = plt.subplots(1, 2, figsize=(8, 3.6))
    for ax, field, label in zip(
            axes, ("abundance_rmse", "mean_sad_deg"),
            ("abundance RMSE", "recovery SAD (deg)")):
        blind = np.array([r[field] for r in rows if r["arm"] == "blind"])
        strat = np.array([r[field] for r in rows if r["arm"] == "stratified"])
        delta = strat - blind
        half = 1.96 * delta.std(ddof=1) / np.sqrt(delta.size)
        w_stat, w_p = stats.wilcoxon(delta)
        print(f"\n[11] {label} over {blind.size} paired scenes (full 30-rep "
              f"consensus, both arms)")
        print(f"     blind      mean={blind.mean():.4f} sd={blind.std(ddof=1):.4f}")
        print(f"     stratified mean={strat.mean():.4f} sd={strat.std(ddof=1):.4f}")
        print(f"     paired diff (stratified - blind) {delta.mean():+.4f} "
              f"95% CI [{delta.mean() - half:+.4f}, {delta.mean() + half:+.4f}]  "
              f"Wilcoxon p={w_p:.4f}")

        for b, s in zip(blind, strat):
            ax.plot([0, 1], [b, s], "-", color="#bbbbbb", lw=0.8, zorder=1)
        ax.scatter(np.zeros_like(blind), blind, s=26, color="#1f77b4", zorder=2,
                  label="blind consensus")
        ax.scatter(np.ones_like(strat), strat, s=26, color="#d62728", zorder=2,
                  label="stratified consensus")
        ax.set_xticks([0, 1])
        ax.set_xticklabels(["blind", "stratified"])
        ax.set_xlim(-0.35, 1.35)
        ax.set_ylabel(label)
        ax.set_title(f"paired diff {delta.mean():+.3f}, p={w_p:.4f}", fontsize=8)
    axes[0].legend(frameon=False, fontsize=7)
    fig.suptitle("Full 30-replicate consensus, blind vs. stratified, "
                 f"{len(rows) // 2} synthetic scenes", fontsize=9)
    viz.save(fig, out / "fig13_consensus_rmse.png")

    print(f"\n[11] table and figure written to {out}")


if __name__ == "__main__":
    main()
