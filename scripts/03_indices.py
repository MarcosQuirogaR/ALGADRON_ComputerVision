"""Figure 4 + NDVI hero panel: the radiometric index stack as a facet grid.

The NDVI-positive fraction reported here is computed over the framework-wide
surveyed-pixel mask, the same denominator the unmixing stages divide by, so that
the index-based and unmixing-based coverage figures are directly comparable
rather than two fractions of two different populations.

Usage:
    uv run python 03_indices.py --input ../data/flight-2/Zona_Captura_27-44_mosaic.bip.hdr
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
from algadron_hsi.indices import compute_indices, INDEX_DEFINITIONS
from algadron_hsi.perf import stage_timer
from algadron_hsi import viz


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True)
    parser.add_argument("--output-dir", default="../mdpi-report/figures")
    parser.add_argument("--ndvi-threshold", type=float, default=0.25)
    args = parser.parse_args()

    viz.use_paper_style()
    cube = open_cube(args.input)
    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)

    with stage_timer("03_indices", out, cube.scene_key):
        valid = cube.scene_valid_mask()
        maps = compute_indices(cube, valid=valid)
        names = [d.name for d in INDEX_DEFINITIONS]
        valid_px = int(valid.sum())

        # ── NDVI hero panel: true colour, NDVI, and the algae it reveals ────
        ndvi = maps["NDVI"]
        bands = cube.read_bands([651, 550, 449])
        rgb = np.dstack([viz.stretch(bands[wl]) for wl in (651, 550, 449)])
        rgb[~valid] = 1.0
        thr = args.ndvi_threshold
        algae = valid & (ndvi >= thr)
        algae_px = int(algae.sum())
        frac = 100.0 * algae_px / max(valid_px, 1)

        step = viz.display_step(cube.n_rows, cube.n_cols)
        fig, axes = plt.subplots(1, 3, figsize=(12, 4.2))
        axes[0].imshow(rgb[::step, ::step])
        axes[0].set_title("(a) True colour")
        im = axes[1].imshow(np.ma.masked_invalid(ndvi[::step, ::step]),
                            cmap="RdYlGn", vmin=-0.2, vmax=0.8)
        axes[1].set_title("(b) NDVI")
        fig.colorbar(im, ax=axes[1], fraction=0.046, pad=0.02)
        overlay = rgb.copy()
        overlay[algae] = np.array([0.10, 0.90, 0.20])   # highlight algae in green
        axes[2].imshow(overlay[::step, ::step])
        axes[2].set_title(f"(c) NDVI >= {thr:.2f} (algae)")
        for ax in axes:
            ax.set_axis_off()
        viz.map_marks(axes[0], cube.pixel_size[0] * step,
                      10, bar_xy=(0.05, 0.06), arrow_xy=(0.9, 0.85), fontsize=8)
        fig.suptitle(f"NDVI reveals emergent macroalgae "
                     f"({frac:.1f}% of the surveyed area)")
        viz.save(fig, out / "fig_ndvi_hero.png")

        with open(out / "table04_ndvi_reference.csv", "w", newline="",
                  encoding="utf-8") as fh:
            w = csv.writer(fh)
            w.writerow(["scene", "ndvi_threshold", "valid_pixels",
                        "ndvi_positive_pixels", "ndvi_positive_area_m2",
                        "pct_of_valid"])
            w.writerow([cube.scene_key, thr, valid_px, algae_px,
                        f"{algae_px * cube.pixel_area:.2f}", f"{frac:.2f}"])
        print(f"[03] NDVI >= {thr}: {algae_px} px = "
              f"{algae_px * cube.pixel_area:.1f} m2 = {frac:.2f}% of "
              f"{valid_px} surveyed pixels")

        # ── Index facet grid (Fig. 4) ───────────────────────────────────────
        ncols = 4
        nrows = int(np.ceil(len(names) / ncols))
        fig, axes = plt.subplots(nrows, ncols, figsize=(3 * ncols, 2.6 * nrows))
        for i, name in enumerate(names):
            ax = axes.ravel()[i]
            im = ax.imshow(viz.stretch(maps[name][::step, ::step]), cmap="RdYlGn")
            ax.set_title(name)
            ax.set_axis_off()
            fig.colorbar(im, ax=ax, fraction=0.046, pad=0.02)
        for i in range(len(names), nrows * ncols):
            axes.ravel()[i].set_axis_off()
        fig.suptitle("Radiometric index stack")
        viz.save(fig, out / "fig04_indices.png")

    print(f"[03] index facet grid written to {out}")


if __name__ == "__main__":
    main()
