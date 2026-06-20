"""Figures 5-6 + Tables 3: VCA endmember spectra, MNF simplex, spectral angles.

Endmembers are reconstructed from the leading MNF components rather than taken
as raw scene pixels, so the noise whitening reaches the unmixing instead of
stopping at the vertex search. A reconstruction-residual sweep over the
endmember count supplies the evidence for the chosen p.

Usage:
    uv run python 04_endmembers.py --input ../data/flight-2/Zona_Captura_27-44_mosaic.bip.hdr
"""

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from algadron_hsi.consensus import consensus_endmembers
from algadron_hsi.io import open_cube, sample_valid_pixels
from algadron_hsi.mnf import NOISE_ESTIMATORS, load_or_fit_mnf
from algadron_hsi.labeling import (DEFAULT_METRIC, MAX_MATCH_ANGLE_DEG,
                                   describe_endmembers, label_endmembers)
from algadron_hsi.paths import endmembers_path
from algadron_hsi.perf import stage_timer
from algadron_hsi.separability import METRICS, pairwise_angles
from algadron_hsi.unmixing import (extract_denoised_endmembers, fcls,
                                   reconstruction_residual)
from algadron_hsi import viz

# Pixels used for the model-order sweep. Smaller than the extraction sample
# because the sweep solves the unmixing once per candidate p.
_ORDER_SWEEP_PIXELS = 20_000


def sweep_model_order(model, pixels: np.ndarray, k: int, p_values: range,
                      seed: int = 0) -> list[tuple[int, float]]:
    """Mean relative reconstruction residual as a function of endmember count.

    The evaluation subset is drawn at random rather than taken from the head of
    `pixels`: the sample is collected block by block down the mosaic, so its
    leading rows all come from the top of the scene and scoring on them would
    measure the fit over one end of the survey rather than over the whole of it.
    """
    rng = np.random.default_rng(seed)
    take = min(_ORDER_SWEEP_PIXELS, pixels.shape[0])
    sample = pixels[rng.choice(pixels.shape[0], size=take, replace=False)]
    curve: list[tuple[int, float]] = []
    for p in p_values:
        _, endmembers = extract_denoised_endmembers(model, pixels, k, p, seed=seed)
        abundance = fcls(sample, endmembers)
        residual = float(np.nanmean(reconstruction_residual(sample, endmembers,
                                                            abundance)))
        curve.append((p, residual))
        print(f"[04]   p={p}: mean relative residual = {residual:.4f}")
    return curve


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True)
    parser.add_argument("--output-dir", default="../mdpi-report/figures")
    parser.add_argument("--n-endmembers", type=int, default=7)
    parser.add_argument("--noise-estimator", default="shift-difference",
                        choices=NOISE_ESTIMATORS)
    parser.add_argument("--max-match-angle", type=float,
                        default=MAX_MATCH_ANGLE_DEG)
    parser.add_argument("--metric", default=DEFAULT_METRIC, choices=METRICS,
                        help="space in which spectral angles are measured")
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--replicates", type=int, default=30,
                        help="bootstrap replicates for consensus extraction")
    parser.add_argument("--sample-fraction", type=float, default=0.5)
    parser.add_argument("--p-vegetated", type=int, default=2,
                        help="vertices reserved for the vegetated stratum")
    parser.add_argument("--blind-search", action="store_true",
                        help="disable index stratification (ablation baseline)")
    parser.add_argument("--skip-order-sweep", action="store_true")
    args = parser.parse_args()

    viz.use_paper_style()
    cube = open_cube(args.input)
    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    p = args.n_endmembers

    with stage_timer("04_endmembers", out, cube.scene_key):
        model = load_or_fit_mnf(cube, out, noise_estimator=args.noise_estimator)
        k = max(model.suggest_k(), p + 1)
        pixels = sample_valid_pixels(cube, max_pixels=200_000, seed=args.seed)
        print(f"[04] k = {k}; extraction sample = {pixels.shape[0]} pixels "
              f"(seed {args.seed})")

        # ── Model order: residual vs endmember count (Fig. 5a) ──────────────
        if not args.skip_order_sweep:
            curve = sweep_model_order(model, pixels, k, range(3, 11), seed=args.seed)
            with open(out / "table05_model_order.csv", "w", newline="",
                      encoding="utf-8") as fh:
                writer = csv.writer(fh)
                writer.writerow(["n_endmembers", "mean_relative_residual"])
                writer.writerows([[q, f"{r:.5f}"] for q, r in curve])
            fig, ax = plt.subplots(figsize=(5, 3.4))
            ax.plot(*zip(*curve), "o-", color="#1f6f43")
            ax.axvline(p, color="#d62728", ls="--", label=f"selected p={p}")
            ax.set_xlabel("number of endmembers $p$")
            ax.set_ylabel("mean relative residual")
            ax.set_title("Reconstruction residual vs model order")
            ax.legend(frameon=False)
            viz.save(fig, out / "fig04b_model_order.png")

        # ── Endmember extraction by stratified consensus ────────────────────
        consensus = consensus_endmembers(
            cube, model, k, p, n_replicates=args.replicates,
            sample_fraction=args.sample_fraction, stratified=not args.blind_search,
            p_vegetated=args.p_vegetated, seed=args.seed)
        endmembers = consensus.endmembers
        print(f"[04] consensus over {consensus.n_replicates} replicates; "
              f"recovery frequency = "
              + ", ".join(f"{f:.2f}" for f in consensus.frequency))

        # Clustering the recovered vertices can yield fewer groups than the p
        # vertices requested, because vertices from different replicates merge
        # when they describe the same surface. Asking for more endmembers than
        # the scene supports therefore returns a shorter list, and every stage
        # below must follow the count actually obtained rather than the count
        # requested. That saturation is a result in itself: it is the data
        # declining to supply more distinct surfaces.
        if endmembers.shape[0] != p:
            print(f"[04] requested p = {p} but the consensus supports "
                  f"{endmembers.shape[0]} distinct endmembers; continuing with "
                  f"{endmembers.shape[0]}")
            p = endmembers.shape[0]

        # ── A-posteriori ecological labelling and canonical reordering ──────
        # VCA returns vertices in arbitrary order; match each to a literature
        # reference class by spectral angle and reorder into the canonical class
        # order, so every downstream figure and table is consistently labelled.
        label = label_endmembers(endmembers, cube.wavelengths,
                                 max_angle_deg=args.max_match_angle,
                                 metric=args.metric)
        endmembers = endmembers[label.order]
        descriptors = describe_endmembers(endmembers, cube.wavelengths)
        labels = label.display_labels(descriptors)
        np.save(endmembers_path(out, cube), endmembers)
        with open(out / "table03_endmember_labels.csv", "w", newline="",
                  encoding="utf-8") as fh:
            writer = csv.writer(fh)
            writer.writerow(["endmember", "reported_as", "library_match",
                             "match_angle_deg", "supported", "recovery_frequency",
                             "cluster_dispersion_deg", "n_recovered"])
            for j, (name, ang, ok) in enumerate(
                    zip(label.labels, label.match_angle, label.accepted)):
                src = int(label.order[j])
                writer.writerow([j, labels[j], name, f"{ang:.1f}", int(ok),
                                 f"{consensus.frequency[src]:.2f}",
                                 f"{consensus.dispersion[src]:.1f}",
                                 consensus.members[src]])
        print("[04] reported endmembers: "
              + ", ".join(f"{r} [{n} {a:.0f} deg{'' if ok else ', rejected'}]"
                          for r, n, a, ok in zip(labels, label.labels,
                                                 label.match_angle, label.accepted)))
        print(f"[04] {int(label.accepted.sum())}/{p} matches within "
              f"{args.max_match_angle:g} deg of a reference spectrum")

        # ── Endmember reflectance spectra (Fig. 5) ──────────────────────────
        fig, ax = plt.subplots(figsize=(6, 4))
        for j in range(p):
            ax.plot(cube.wavelengths, endmembers[j],
                    color=viz.CLASS_COLORS[j % len(viz.CLASS_COLORS)],
                    ls="-" if label.accepted[j] else "--",
                    label=labels[j])
        ax.axvline(515, color="gray", ls=":", lw=0.8)
        ax.axvline(700, color="gray", ls=":", lw=0.8)
        ax.set_xlabel("wavelength (nm)")
        ax.set_ylabel("reflectance")
        ax.set_title("VCA endmember spectra (MNF-denoised)")
        ax.legend(frameon=False, fontsize=7, ncol=2)
        viz.save(fig, out / "fig05_endmembers.png")

        # ── MNF simplex projection (Fig. 6) ─────────────────────────────────
        scores = model.transform(pixels, k)
        fig, ax = plt.subplots(figsize=(5, 4))
        ax.scatter(scores[:, 0], scores[:, 1], s=2, c="#bbbbbb", alpha=0.4,
                   label="pixels")
        vertex_scores = model.transform(endmembers, k)
        ax.scatter(vertex_scores[:, 0], vertex_scores[:, 1], s=60, c="#d62728",
                   marker="^", edgecolor="k", zorder=3, label="endmembers")
        ax.set_xlabel("MNF 1")
        ax.set_ylabel("MNF 2")
        ax.set_title("Scene pixels and extracted endmembers in MNF space")
        ax.legend(frameon=False)
        viz.save(fig, out / "fig06_simplex.png")

        # ── Spectral angle table (Table 3) ──────────────────────────────────
        # Reported under both the conventional full-VNIR angle and the
        # pigment-diagnostic visible-region angle, so the effect of the choice is
        # visible rather than buried in a default.
        alternative = "visible" if args.metric == "vnir" else "vnir"
        for metric, suffix in ((args.metric, ""), (alternative, f"_{alternative}")):
            angles = pairwise_angles(endmembers, cube.wavelengths, metric=metric)
            # Row and column headers are the reported labels, not the canonical
            # class names: with p above the library size some endmembers have no
            # class, and indexing a fixed 7-name list by j fell off the end.
            with open(out / f"table03_spectral_angles{suffix}.csv", "w",
                      newline="", encoding="utf-8") as fh:
                writer = csv.writer(fh)
                writer.writerow([f"metric={metric}"] + labels)
                for j in range(p):
                    writer.writerow([labels[j]]
                                    + [f"{angles[j, l]:.1f}" for l in range(p)])
            off_diag = angles[~np.eye(p, dtype=bool)]
            print(f"[04] min pairwise angle ({metric}) = {off_diag.min():.1f} deg")

    print(f"[04] figures + tables written to {out}")


if __name__ == "__main__":
    main()
