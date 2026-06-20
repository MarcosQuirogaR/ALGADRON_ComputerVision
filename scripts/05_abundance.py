"""Figure 7 + reconstruction residual: streaming FCLS abundance estimation.

The abundance cube and the residual map are written straight to disk as memory
mapped arrays, block by block, so the working set stays governed by the block
height and the band count rather than by the scene extent.

The separability-aware hard classification and the reported areas are produced by
06_classify_areas.py from the cube written here. This stage also writes the
unaggregated maximum-abundance map for reference, under its own name, so the two
stages never contend for the same output files.

Usage:
    uv run python 05_abundance.py --input ../data/flight-2/Zona_Captura_27-44_mosaic.bip.hdr
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from algadron_hsi.io import open_cube, sample_valid_pixels
from algadron_hsi.mnf import NOISE_ESTIMATORS, load_or_fit_mnf
from algadron_hsi.labeling import label_endmembers
from algadron_hsi.paths import abundance_path, endmembers_path, residual_path
from algadron_hsi.perf import stage_timer
from algadron_hsi.unmixing import (extract_denoised_endmembers, fcls,
                                   reconstruction_residual)
from algadron_hsi import viz


def _load_or_extract_endmembers(cube, out: Path, p: int,
                                noise_estimator: str) -> np.ndarray:
    """Reuse this scene's cached endmembers, extracting them if absent."""
    cached = endmembers_path(out, cube)
    if cached.exists():
        return np.load(cached)
    model = load_or_fit_mnf(cube, out, noise_estimator=noise_estimator)
    k = max(model.suggest_k(), p + 1)
    pixels = sample_valid_pixels(cube, max_pixels=200_000)
    _, endmembers = extract_denoised_endmembers(model, pixels, k, p)
    endmembers = endmembers[label_endmembers(endmembers, cube.wavelengths).order]
    np.save(cached, endmembers)
    return endmembers


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True)
    parser.add_argument("--output-dir", default="../mdpi-report/figures")
    parser.add_argument("--n-endmembers", type=int, default=7)
    parser.add_argument("--noise-estimator", default="shift-difference",
                        choices=NOISE_ESTIMATORS)
    parser.add_argument("--fcls-method", default="exact", choices=("exact", "pgd"))
    args = parser.parse_args()

    viz.use_paper_style()
    cube = open_cube(args.input)
    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    p = args.n_endmembers

    with stage_timer("05_abundance", out, cube.scene_key):
        endmembers = _load_or_extract_endmembers(cube, out, p, args.noise_estimator)

        # ── Streaming FCLS, written straight to disk ────────────────────────
        abundance = np.lib.format.open_memmap(
            abundance_path(out, cube), mode="w+", dtype=np.float32,
            shape=(cube.n_rows, cube.n_cols, p))
        residual = np.lib.format.open_memmap(
            residual_path(out, cube), mode="w+", dtype=np.float32,
            shape=(cube.n_rows, cube.n_cols))

        for rsl, block in cube.iter_blocks():
            mask = cube.valid_mask(block)
            a = np.full((block.shape[0], p), np.nan, dtype=np.float32)
            r = np.full(block.shape[0], np.nan, dtype=np.float32)
            if mask.any():
                solved = fcls(block[mask], endmembers, method=args.fcls_method)
                a[mask] = solved
                r[mask] = reconstruction_residual(block[mask], endmembers, solved)
            rows = rsl.stop - rsl.start
            abundance[rsl] = a.reshape(rows, cube.n_cols, p)
            residual[rsl] = r.reshape(rows, cube.n_cols)
        abundance.flush()
        residual.flush()

        finite = np.isfinite(residual)
        print(f"[05] mean relative reconstruction residual = "
              f"{float(residual[finite].mean()):.4f} "
              f"(median {float(np.median(residual[finite])):.4f}, "
              f"p95 {float(np.percentile(residual[finite], 95)):.4f})")

        # ── Abundance maps (Fig. 7) ─────────────────────────────────────────
        ncols = 4
        nrows = int(np.ceil(p / ncols))
        fig, axes = plt.subplots(nrows, ncols, figsize=(3 * ncols, 2.6 * nrows))
        for j in range(p):
            ax = axes.ravel()[j]
            im = ax.imshow(viz.for_display(abundance[:, :, j]), cmap="magma",
                           vmin=0, vmax=1)
            ax.set_title(viz.CLASS_NAMES[j])
            ax.set_axis_off()
            fig.colorbar(im, ax=ax, fraction=0.046, pad=0.02)
        for j in range(p, nrows * ncols):
            axes.ravel()[j].set_axis_off()
        fig.suptitle("FCLS sub-pixel abundance maps")
        viz.save(fig, out / "fig07_abundance.png")

        # ── Reconstruction residual (model adequacy) ────────────────────────
        fig, axes = plt.subplots(1, 2, figsize=(9, 3.6),
                                 gridspec_kw={"width_ratios": [1.25, 1]})
        im = axes[0].imshow(viz.for_display(residual), cmap="inferno",
                            vmin=0, vmax=float(np.percentile(residual[finite], 99)))
        axes[0].set_title("Relative reconstruction residual")
        axes[0].set_axis_off()
        fig.colorbar(im, ax=axes[0], fraction=0.046, pad=0.02)
        axes[1].hist(residual[finite][::37], bins=80, color="#1f6f43")
        axes[1].set_xlabel(r"$\|x - Ma\|_2 / \|x\|_2$")
        axes[1].set_ylabel("pixels")
        axes[1].set_title("Residual distribution")
        viz.save(fig, out / "fig07b_residual.png")

    print(f"[05] abundance cube and residual written to {out}")


if __name__ == "__main__":
    main()
