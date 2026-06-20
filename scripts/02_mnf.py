"""Figures 2-3: MNF eigenvalue scree plot and leading eigenimages.

Fits the MNF transform once and caches it beside the figures, so that the
endmember and abundance stages reuse it instead of streaming the cube again.

Usage:
    uv run python 02_mnf.py --input ../data/flight-2/Zona_Captura_27-44_mosaic.bip.hdr
"""

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from algadron_hsi.io import open_cube
from algadron_hsi.mnf import NOISE_ESTIMATORS, load_or_fit_mnf
from algadron_hsi.perf import stage_timer
from algadron_hsi import viz

# Longest display edge for the eigenimage panels. The figures are printed a few
# centimetres wide, so decimating to this size is visually lossless and keeps the
# score array bounded regardless of how large the mosaic is.
_MAX_DISPLAY_EDGE = 1600


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True)
    parser.add_argument("--output-dir", default="../mdpi-report/figures")
    parser.add_argument("--display-components", type=int, default=6)
    parser.add_argument("--noise-estimator", default="shift-difference",
                        choices=NOISE_ESTIMATORS)
    parser.add_argument("--snr-floor", type=float, default=1.5)
    parser.add_argument("--refit", action="store_true",
                        help="ignore any cached transform for this scene")
    args = parser.parse_args()

    viz.use_paper_style()
    cube = open_cube(args.input)
    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)

    with stage_timer("02_mnf", out, cube.scene_key):
        model = load_or_fit_mnf(cube, out, noise_estimator=args.noise_estimator,
                                refit=args.refit)
        k = model.suggest_k(snr_floor=args.snr_floor)
        clamped = model.k_is_clamped(snr_floor=args.snr_floor)
        np.save(out / "mnf_eigenvalues.npy", model.eigenvalues)
        retained = model.snr_ratio()[k - 1] * 100
        print(f"[02] noise estimator = {model.noise_estimator}")
        print(f"[02] suggested k = {k}"
              + (" (set by clamp, not by the floor)" if clamped else "")
              + f"; SNR retained at k = {retained:.1f}%")

        with open(out / "table02_mnf.csv", "w", newline="", encoding="utf-8") as fh:
            writer = csv.writer(fh)
            writer.writerow(["scene", "noise_estimator", "snr_floor", "k",
                             "k_clamped", "snr_retained_pct", "n_pixels",
                             "eig1", "eig_k", "eig_last"])
            writer.writerow([cube.scene_key, model.noise_estimator, args.snr_floor,
                             k, int(clamped), f"{retained:.1f}", model.n_pixels,
                             f"{model.eigenvalues[0]:.3f}",
                             f"{model.eigenvalues[k - 1]:.3f}",
                             f"{model.eigenvalues[-1]:.3g}"])

        # ── Scree plot (Fig. 2) ─────────────────────────────────────────────
        fig, ax = plt.subplots(figsize=(6, 4))
        ev = np.clip(model.eigenvalues, 1e-6, None)
        ax.semilogy(np.arange(1, len(ev) + 1), ev, ".-", color="#1f6f43", ms=4)
        ax.axhline(args.snr_floor, color="#888888", ls=":", lw=1.0,
                   label=f"retention floor ({args.snr_floor:g})")
        ax.axvline(k, color="#d62728", ls="--", label=f"retained k={k}")
        ax.set_xlabel("MNF component")
        ax.set_ylabel("eigenvalue (∝ SNR)")
        ax.set_title("MNF eigenvalue spectrum")
        ax.legend(frameon=False)
        viz.save(fig, out / "fig02_scree.png")

        # ── Leading eigenimages (Fig. 3) ────────────────────────────────────
        n_disp = args.display_components
        step = max(1, int(np.ceil(max(cube.n_rows, cube.n_cols) / _MAX_DISPLAY_EDGE)))
        rows_out = len(range(0, cube.n_rows, step))
        cols_out = len(range(0, cube.n_cols, step))
        scores = np.full((rows_out, cols_out, n_disp), np.nan, dtype=np.float32)
        for rsl, block in cube.iter_blocks():
            mask = cube.valid_mask(block)
            proj = model.transform(block, n_disp)
            proj[~mask] = np.nan
            proj = proj.reshape(rsl.stop - rsl.start, cube.n_cols, n_disp)
            # Keep only the decimated rows that fall inside this block.
            keep = [r for r in range(rsl.start, rsl.stop) if r % step == 0]
            if not keep:
                continue
            dest = slice(keep[0] // step, keep[-1] // step + 1)
            scores[dest] = proj[[r - rsl.start for r in keep]][:, ::step, :]

        ncols = 3
        nrows = int(np.ceil(n_disp / ncols))
        fig, axes = plt.subplots(nrows, ncols, figsize=(3 * ncols, 3 * nrows))
        for c in range(n_disp):
            ax = axes.ravel()[c]
            ax.imshow(viz.stretch(scores[:, :, c]), cmap="gray")
            ax.set_title(f"MNF {c + 1}")
            ax.set_axis_off()
        for c in range(n_disp, nrows * ncols):
            axes.ravel()[c].set_axis_off()
        fig.suptitle("Leading MNF eigenimages")
        viz.save(fig, out / "fig03_eigenimages.png")

    print(f"[02] MNF figures written to {out}")


if __name__ == "__main__":
    main()
