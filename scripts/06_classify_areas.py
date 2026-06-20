"""Figure 8 + Table 4: separability-gated hard classification and areas.

Reloads the abundance cube written by 05_abundance.py (no re-solve) and derives
the hard benthic map at the level the data actually support. A class is reported
in its own right only if it passes the separability gate: its minimum pairwise
spectral angle to every other endmember must exceed `--sep-angle`. Vertices that
fail are aggregated into a single background group, so the per-class areas are
not an artefact of splitting one physical surface across several
indistinguishable vertices.

The gate is a property of the endmember set, so it can decide differently on two
scenes of the same survey. Reporting each scene under its own taxonomy would make
their areas incomparable, so `--report-classes` pins one taxonomy across a study;
the gate decision for each scene is always written out regardless.

Usage:
    uv run python 06_classify_areas.py --input <scene>.bip.hdr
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
from algadron_hsi.labeling import DEFAULT_METRIC
from algadron_hsi.paths import abundance_path, endmembers_path, residual_path
from algadron_hsi.perf import stage_timer
from algadron_hsi.separability import METRICS, min_pairwise_angle
from algadron_hsi import viz

# Aggregated legend: separable classes kept distinct, the rest merged.
AGG_NAME = "substrate & water"
AGG_COLOR = "#c9b483"


def _recovery_frequency(out_dir: Path, p: int) -> np.ndarray:
    """Per-class recovery frequency written by the consensus extraction stage.

    Absent that file the gate cannot judge stability, so every class is treated
    as fully recovered and the decision falls back to separability alone.
    """
    path = out_dir / "table03_endmember_labels.csv"
    if not path.exists():
        return np.ones(p)
    frequency = np.ones(p)
    with open(path, newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            index = int(row["endmember"])
            if index < p and row.get("recovery_frequency"):
                frequency[index] = float(row["recovery_frequency"])
    return frequency


def _reported_names(out_dir: Path, p: int) -> list[str] | None:
    """Names stage 04 chose to report each endmember under, if available."""
    path = out_dir / "table03_endmember_labels.csv"
    if not path.exists():
        return None
    names = [""] * p
    with open(path, newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            index = int(row["endmember"])
            if index < p and row.get("reported_as"):
                names[index] = row["reported_as"]
    return names if all(names) else None


def _hard_labels(abundance, min_abundance: float, block_rows: int = 512):
    """Maximum-abundance labels and the dominant fraction, streamed by row-block.

    The abundance cube is memory mapped; reducing it in blocks keeps the working
    set bounded rather than pulling the whole cube in to take an argmax.
    """
    n_rows, n_cols, _ = abundance.shape
    labels = np.full((n_rows, n_cols), -1, dtype=np.int8)
    for r0 in range(0, n_rows, block_rows):
        r1 = min(r0 + block_rows, n_rows)
        chunk = np.asarray(abundance[r0:r1])
        dominant = np.nanmax(chunk, axis=2)
        best = np.argmax(np.nan_to_num(chunk, nan=-1.0), axis=2).astype(np.int8)
        best[dominant < min_abundance] = -1
        best[~np.isfinite(dominant)] = -1
        labels[r0:r1] = best
    return labels


def _refine(labels: np.ndarray, p: int, min_area_px: int) -> np.ndarray:
    """Morphological closing/opening then removal of undersized components."""
    refined = labels.copy()
    for j in range(p):
        cls = labels == j
        cls = ndimage.binary_closing(cls, iterations=1)
        cls = ndimage.binary_opening(cls, iterations=1)
        lab, n = ndimage.label(cls)
        if n:
            sizes = ndimage.sum(np.ones_like(lab), lab, index=np.arange(1, n + 1))
            small = np.isin(lab, np.where(sizes < min_area_px)[0] + 1)
            cls[small] = False
        refined[cls] = j
        refined[(labels == j) & ~cls] = -1
    return refined


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True)
    parser.add_argument("--output-dir", default="../mdpi-report/figures")
    parser.add_argument("--min-abundance", type=float, default=0.5)
    parser.add_argument("--min-area-px", type=int, default=25)
    parser.add_argument("--sep-angle", type=float, default=10.0,
                        help="min pairwise spectral angle (deg) to keep a class "
                             "distinct; quoted in the units of --metric")
    parser.add_argument("--metric", default=DEFAULT_METRIC, choices=METRICS,
                        help="space in which spectral angles are measured")
    parser.add_argument("--min-frequency", type=float, default=0.8,
                        help="minimum consensus recovery frequency to report a "
                             "class in its own right")
    parser.add_argument("--report-classes", default="",
                        help="comma-separated class names to report individually, "
                             "overriding this scene's own gate decision so that "
                             "several scenes share one taxonomy")
    parser.add_argument("--max-class-residual", type=float, default=0.5,
                        help="a class whose median relative reconstruction "
                             "residual exceeds this is not described by the "
                             "mixture model and is aggregated rather than named")
    args = parser.parse_args()

    viz.use_paper_style()
    out = Path(args.output_dir)
    cube = open_cube(args.input)

    with stage_timer("06_classify", out, cube.scene_key):
        abundance = np.load(abundance_path(out, cube), mmap_mode="r")
        endmembers = np.load(endmembers_path(out, cube))
        p = abundance.shape[2]
        names = _reported_names(out, p) or viz.CLASS_NAMES[:p]

        # ── Tiered reporting: separability, with stability as confidence ────
        # A spectrally distinguishable class is reported, and its recovery
        # frequency is reported with it. Classes recovered in most replicates are
        # established; those recovered less often are provisional. Suppressing the
        # latter would discard a real detection because it is hard to find, while
        # promoting them silently would present a resample artefact as a result;
        # naming the tier does neither, and leaves the reader holding the same
        # evidence the analysis had.
        min_angle = min_pairwise_angle(endmembers, cube.wavelengths,
                                       metric=args.metric)
        frequency = _recovery_frequency(out, p)
        separable = min_angle > args.sep_angle
        established = separable & (frequency >= args.min_frequency)
        provisional = separable & ~established
        gated = separable
        print("[06] per-class recovery frequency: "
              + ", ".join(f"{n}={f:.2f}" for n, f in zip(names, frequency)))
        if args.report_classes:
            wanted = {n.strip() for n in args.report_classes.split(",") if n.strip()}
            separable = np.array([n in wanted for n in names])
            print(f"[06] taxonomy pinned to: {', '.join(sorted(wanted))}")
        else:
            separable = gated
        print("[06] per-class min spectral angle (deg): "
              + ", ".join(f"{n}={a:.1f}" for n, a in zip(names, min_angle)))
        print(f"[06] reported (angle > {args.sep_angle:g} deg): "
              + (", ".join(n for n, s in zip(names, gated) if s) or "(none)"))
        print("[06]   established (frequency >= "
              f"{args.min_frequency:g}): "
              + (", ".join(n for n, s in zip(names, established) if s) or "(none)"))
        print("[06]   provisional: "
              + (", ".join(f"{n} ({f:.2f})"
                           for n, s, f in zip(names, provisional, frequency) if s)
                 or "(none)"))
        if args.report_classes and not np.array_equal(gated, separable):
            differing = [n for n, g, s in zip(names, gated, separable) if g != s]
            print(f"[06] NOTE: pinned taxonomy differs from this scene's gate for: "
                  f"{', '.join(differing)}")

        # ── Hard labels, refinement, pixel budget ───────────────────────────
        labels = _hard_labels(abundance, args.min_abundance)
        refined = _refine(labels, p, args.min_area_px)
        pixel_area = cube.pixel_area

        # ── Model adequacy per class ────────────────────────────────────────
        # Separability and recovery frequency both describe the endmember set.
        # Neither asks whether the mixture model actually reproduces the pixels
        # a class ends up owning, and on this survey that question has a
        # different answer: the scene contains standing water but the vertex
        # search finds no water endmember at any model order, so water pixels
        # are reconstructed from whichever endmembers are darkest and are then
        # labelled with one of them. The class looks vegetated because its
        # endmember is, while the pixels beneath it are not.
        #
        # The residual already computed by the abundance stage detects this
        # without any reference data: a class whose spectra the endmember set
        # cannot reconstruct carries a high residual wherever it is assigned.
        # Gating on it stops the mixture model from naming a surface it does
        # not describe.
        class_residual = np.full(p, np.nan)
        residual_file = residual_path(out, cube)
        if residual_file.exists():
            residual = np.load(residual_file, mmap_mode="r")
            for j in range(p):
                block = residual[refined == j]
                block = block[np.isfinite(block)]
                if block.size:
                    class_residual[j] = float(np.median(block))
            adequate = ~(class_residual > args.max_class_residual)
            print("[06] per-class median residual: "
                  + ", ".join(f"{n}={r:.2f}" for n, r in zip(names, class_residual)))
            rejected = [n for n, a in zip(names, adequate) if not a]
            if rejected:
                print(f"[06] not described by the mixture model (residual > "
                      f"{args.max_class_residual:g}), aggregated: "
                      + ", ".join(rejected))
            separable = separable & adequate
            established = established & adequate
            provisional = provisional & adequate
        else:
            print("[06] no residual map found; model-adequacy gate skipped")

        total_px = cube.n_rows * cube.n_cols
        valid_px = int(cube.scene_valid_mask().sum())
        above_px = int((labels >= 0).sum())
        classified_px = int((refined >= 0).sum())
        dropped_px = int(((labels >= 0) & (refined < 0)).sum())

        with open(out / "table04_pixel_budget.csv", "w", newline="",
                  encoding="utf-8") as fh:
            w = csv.writer(fh)
            w.writerow(["stage", "pixels", "area_m2", "pct_of_valid"])
            for stage, n in (("mosaic extent", total_px),
                             ("surveyed (valid)", valid_px),
                             ("above dominant-abundance threshold", above_px),
                             ("retained after morphological refinement", classified_px),
                             ("rejected by refinement", dropped_px)):
                pct = 100.0 * n / max(valid_px, 1)
                w.writerow([stage, n, f"{n * pixel_area:.2f}", f"{pct:.2f}"])
        print(f"[06] pixel budget: {total_px} extent -> {valid_px} valid "
              f"({100.0 * valid_px / total_px:.1f}%) -> {classified_px} classified "
              f"({100.0 * classified_px / max(valid_px, 1):.1f}% of valid)")

        # ── Raw per-class areas (transparency) ──────────────────────────────
        with open(out / "table04_areas_raw.csv", "w", newline="",
                  encoding="utf-8") as fh:
            w = csv.writer(fh)
            w.writerow(["class", "pixels", "area_m2", "pct_of_valid",
                        "min_angle_deg", "recovery_frequency",
                        "median_residual", "confidence"])
            for j in range(p):
                n = int((refined == j).sum())
                tier = ("established" if established[j]
                        else "provisional" if provisional[j] else "aggregated")
                w.writerow([names[j], n, f"{n * pixel_area:.2f}",
                            f"{100.0 * n / max(valid_px, 1):.2f}",
                            f"{min_angle[j]:.1f}", f"{frequency[j]:.2f}",
                            f"{class_residual[j]:.3f}", tier])
            w.writerow(["unclassified", valid_px - classified_px,
                        f"{(valid_px - classified_px) * pixel_area:.2f}",
                        f"{100.0 * (valid_px - classified_px) / max(valid_px, 1):.2f}",
                        "", "", "", ""])

        # ── Aggregated areas, all fractions relative to the surveyed area ────
        agg_pixels: dict[str, int] = {}
        for j in range(p):
            key = names[j] if separable[j] else AGG_NAME
            agg_pixels[key] = agg_pixels.get(key, 0) + int((refined == j).sum())
        order = [n for j, n in enumerate(names) if separable[j]] + [AGG_NAME]
        tier_of = {}
        for j, name in enumerate(names):
            if separable[j]:
                tier_of[name] = "established" if established[j] else "provisional"
        with open(out / "table04_areas.csv", "w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh)
            w.writerow(["class", "pixels", "area_m2", "pct_of_valid", "confidence"])
            for key in order:
                n = agg_pixels.get(key, 0)
                w.writerow([key, n, f"{n * pixel_area:.2f}",
                            f"{100.0 * n / max(valid_px, 1):.2f}",
                            tier_of.get(key, "aggregated")])
            unclassified = valid_px - classified_px
            w.writerow(["unclassified", unclassified,
                        f"{unclassified * pixel_area:.2f}",
                        f"{100.0 * unclassified / max(valid_px, 1):.2f}"])

        # ── Aggregated hard-classification map (Fig. 8) ─────────────────────
        agg_id, agg_colors = {}, []
        for j, _ in enumerate(names):
            if separable[j]:
                agg_id[j] = len(agg_colors)
                agg_colors.append(viz.CLASS_COLORS[j])
        bg_id = len(agg_colors)
        agg_colors.append(AGG_COLOR)
        agg_map = np.full(refined.shape, -1, dtype=np.int8)
        for j in range(p):
            agg_map[refined == j] = agg_id.get(j, bg_id)

        fig, ax = plt.subplots(figsize=(6, 5))
        shown = viz.for_display(agg_map)
        ax.imshow(np.ma.masked_where(shown < 0, shown),
                  cmap=ListedColormap(agg_colors), vmin=0, vmax=len(agg_colors) - 1)
        ax.set_title("Hard benthic classification (separability-gated)")
        ax.set_axis_off()
        legend_names = [f"{n} (provisional)" if provisional[j] else n
                        for j, n in enumerate(names) if separable[j]] + [AGG_NAME]
        ax.legend(handles=[plt.Line2D([0], [0], marker="s", ls="",
                                      markerfacecolor=c, markeredgecolor="k", label=n)
                           for n, c in zip(legend_names, agg_colors)],
                  loc="lower right", fontsize=7, frameon=True)
        viz.save(fig, out / "fig08_classification.png")

        vegetated = sum(n for key, n in agg_pixels.items()
                        if "vegetat" in key or "algae" in key)
        green = vegetated * pixel_area
        print(f"[06] vegetated classes = {green:.1f} m2 "
              f"({100.0 * vegetated / max(valid_px, 1):.2f}% "
              f"of surveyed area); background = "
              f"{agg_pixels.get(AGG_NAME, 0) * pixel_area:.1f} m2")


if __name__ == "__main__":
    main()
