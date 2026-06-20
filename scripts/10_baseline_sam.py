"""External baseline: per-pixel Spectral Angle Mapper against the same library.

The paper's own Discussion (Section 4.5, "Relation to Prior Work") names two
external comparators it does not run: a matched-filter/SAM classifier seeded by
the reference library, and an RX-type anomaly detector. Every other comparison
in the paper is internal (single-run vs. consensus, stratified vs. blind,
MNF vs. PCA vs. no transform) -- there is no result anywhere against a method
outside the paper's own pipeline.

SAM (Kruse et al. 1993) is the more direct comparator: it uses the *identical*
seven-class reference library the paper's own labelling stage matches against
(`algadron_hsi/reference_signatures`), so any difference in the resulting class
areas reflects the method -- unsupervised consensus extraction + FCLS + a
three-part reporting gate, vs. a direct per-pixel nearest-reference
classification -- rather than a different target taxonomy. It needs no
endmember extraction at all: every surveyed pixel is assigned to whichever of
the seven references it is spectrally closest to (spectral angle, same "vnir"
metric the paper uses for its own class-matching table), with no notion of
sub-pixel mixing, no consensus, and no separability/frequency/residual gate.

This is therefore also a direct test of the paper's central claim in Section
3.11 (Areas): that an ungated approach overstates vegetated cover relative to
the model-free NDVI reference. SAM is ungated by construction, so it is a clean
outside check on that claim, not a reproduction of the paper's own internal
ablations.

Usage:
    uv run python 10_baseline_sam.py --input <scene>.bip.hdr
"""

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import ListedColormap
from scipy import ndimage

sys.path.insert(0, str(Path(__file__).resolve().parent))
from algadron_hsi.io import open_cube
from algadron_hsi.labeling import (DEFAULT_METRIC, MAX_MATCH_ANGLE_DEG,
                                   load_references)
from algadron_hsi.paths import endmembers_path
from algadron_hsi.perf import stage_timer
from algadron_hsi.separability import spectral_angle_matrix
from algadron_hsi import viz


def _classify_cube(cube, references: np.ndarray, metric: str,
                    block_rows: int | None = None
                    ) -> tuple[np.ndarray, np.ndarray]:
    """Per-pixel nearest-reference label and matching angle, streamed by block.

    Returns (labels, angles), each (n_rows, n_cols); label -1 and angle NaN at
    no-data pixels. No consensus, no sub-pixel mixing: this is the classifier a
    supervised SAM pipeline would run directly against the library.
    """
    n_rows, n_cols = cube.n_rows, cube.n_cols
    labels = np.full((n_rows, n_cols), -1, dtype=np.int8)
    angles = np.full((n_rows, n_cols), np.nan, dtype=np.float32)
    for rsl, block in cube.iter_blocks(block_rows):
        mask = cube.valid_mask(block)
        if not mask.any():
            continue
        cost = spectral_angle_matrix(block[mask], references, cube.wavelengths,
                                     metric=metric)          # (n_valid, n_classes)
        best = np.argmin(cost, axis=1)
        best_angle = cost[np.arange(cost.shape[0]), best]
        rows = n_cols
        block_labels = np.full(block.shape[0], -1, dtype=np.int8)
        block_angles = np.full(block.shape[0], np.nan, dtype=np.float32)
        block_labels[mask] = best.astype(np.int8)
        block_angles[mask] = best_angle.astype(np.float32)
        labels[rsl] = block_labels.reshape(rsl.stop - rsl.start, rows)
        angles[rsl] = block_angles.reshape(rsl.stop - rsl.start, rows)
    return labels, angles


def _fragmentation(mask: np.ndarray) -> tuple[int, float]:
    """Connected-component count and median component size (px) of a class mask.

    A per-pixel classifier with no spatial or sub-pixel model tends to scatter a
    class across many small, spectrally-triggered components rather than the
    contiguous patches a physical surface actually forms; this is a model-free
    way to quantify that without appealing to which labelling is "more correct".
    """
    labelled, n = ndimage.label(mask)
    if n == 0:
        return 0, float("nan")
    sizes = ndimage.sum(np.ones_like(labelled), labelled, index=np.arange(1, n + 1))
    return int(n), float(np.median(sizes))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True)
    parser.add_argument("--output-dir", default="../mdpi-report/figures")
    parser.add_argument("--metric", default=DEFAULT_METRIC)
    parser.add_argument("--max-match-angle", type=float, default=MAX_MATCH_ANGLE_DEG,
                        help="pixels beyond this angle from every reference are "
                             "reported as unassigned, mirroring the endmember "
                             "acceptance threshold the paper's own labelling "
                             "stage uses (Section 2.6)")
    args = parser.parse_args()

    viz.use_paper_style()
    cube = open_cube(args.input)
    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)

    with stage_timer("10_baseline_sam", out, cube.scene_key):
        names, references = load_references(cube.wavelengths)
        labels, angles = _classify_cube(cube, references, args.metric)

        valid = labels >= 0
        n_valid = int(valid.sum())
        confident = valid & (angles <= args.max_match_angle)
        pixel_area = cube.pixel_area

        print(f"[10] SAM classification over {n_valid} surveyed pixels "
              f"({args.metric} metric, "
              f"{args.max_match_angle:g} deg acceptance)")

        rows = []
        veg_confident_px = 0
        for j, name in enumerate(names):
            cls_mask = confident & (labels == j)
            n = int(cls_mask.sum())
            n_frag, med_size = _fragmentation(cls_mask)
            if name in ("green algae", "brown algae", "red algae", "seagrass"):
                veg_confident_px += n
            rows.append(dict(
                class_=name, pixels=n, area_m2=n * pixel_area,
                pct_of_valid=100.0 * n / max(n_valid, 1),
                n_components=n_frag, median_component_px=med_size,
            ))
            print(f"[10]   {name:12s}: {n:9d} px  {100.0 * n / max(n_valid, 1):5.2f}%  "
                  f"{n_frag:6d} components (median {med_size:.1f} px)")

        n_unassigned = int((valid & ~confident).sum())
        rows.append(dict(class_="unassigned (> max angle)", pixels=n_unassigned,
                         area_m2=n_unassigned * pixel_area,
                         pct_of_valid=100.0 * n_unassigned / max(n_valid, 1),
                         n_components="", median_component_px=""))
        print(f"[10]   unassigned (> {args.max_match_angle:g} deg): "
              f"{n_unassigned} px  {100.0 * n_unassigned / max(n_valid, 1):.2f}%")
        print(f"[10] vegetated total (green+brown+red+seagrass, confident only): "
              f"{100.0 * veg_confident_px / max(n_valid, 1):.2f}% of surveyed area")

        with open(out / "table10_baseline_sam.csv", "w", newline="",
                  encoding="utf-8") as fh:
            writer = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
            writer.writeheader()
            writer.writerows(rows)

        # ── Agreement with the paper's own hard classification, if cached ────
        # Recomputing the paper's hard/refined labels here (rather than loading a
        # saved raster, which 06_classify_areas.py does not write) would require
        # re-importing its private helpers; instead this reports SAM's own
        # fragmentation only, which already speaks to spatial coherence without
        # depending on stage 06 having been run first in this session.
        endmembers_file = endmembers_path(out, cube)
        if endmembers_file.exists():
            print(f"[10] note: consensus endmembers found at {endmembers_file.name}; "
                  f"see table04_areas.csv for the paper's own gated result to "
                  f"compare against this table by hand.")

        # ── Figure: SAM hard-label map, same palette as Fig. 8 ───────────────
        display = viz.for_display(labels)
        display_angle = viz.for_display(angles)
        shown = display.copy()
        shown[(display >= 0) & (display_angle > args.max_match_angle)] = len(names)
        colors = viz.CLASS_COLORS[:len(names)] + ["#c9b483"]
        fig, ax = plt.subplots(figsize=(6, 5))
        ax.imshow(np.ma.masked_where(shown < 0, shown),
                  cmap=ListedColormap(colors), vmin=0, vmax=len(colors) - 1)
        ax.set_title(f"SAM baseline classification ({args.metric} metric)")
        ax.set_axis_off()
        legend_names = names + ["unassigned"]
        ax.legend(handles=[plt.Line2D([0], [0], marker="s", ls="",
                                      markerfacecolor=c, markeredgecolor="k", label=n)
                           for n, c in zip(legend_names, colors)],
                  loc="lower right", fontsize=7, frameon=True)
        viz.save(fig, out / "fig12_baseline_sam.png")

    print(f"[10] table and figure written to {out}")


if __name__ == "__main__":
    main()
