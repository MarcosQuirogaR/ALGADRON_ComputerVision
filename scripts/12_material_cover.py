"""Close the missing-water-vertex gap and report cover by endmember composition.

Two independent faults inflate the vegetated cover that stage 06 reports, and
this stage corrects both. Neither correction needs reference data.

**1. The endmember set has no water vertex.** A geometric vertex search cannot
return a class whose pure pixels are absent from the scene it is shown, and on an
exposed beach open water is that class: once the water has drained, the pixels
that remain wet are all shallow films over sand. Every endmember the consensus
search recovers has a near-infrared reflectance of at least 0.14, while water
absorbs strongly there, so the sum-to-one constraint has no way to express a wet
pixel except as a combination of the dry endmembers, and the darkest of them
absorb that role. The two darkest happen to have positive NDVI, so the labelling
stage names them vegetated, and their whole footprint is then counted as
vegetation. Supplying a water endmember from the scene's own darkest-NIR pixels
removes the need for that substitution. The improvement is measurable without any
reference: the mean relative reconstruction residual and, more sharply, the
fraction of pixels the mixture model fails to reproduce at all.

**2. Cover is read off the endmember footprint rather than its composition.**
Stage 06 counts the pixels where a class wins the maximum-abundance rule, which
assigns a mixed pixel entirely to one class, and it decides which classes to sum
as vegetation from the name the labelling stage gave each endmember. Both steps
treat a consensus endmember as a pure material. At 2 cm ground sampling distance
over an April beach the vertex search finds few genuinely pure pixels, so its
vertices are interior points of the true simplex and the consensus cluster-mean
pulls them further inward. Cover here is therefore the abundance sum weighted by
each endmember's own vegetation content, which this stage measures two ways:

  - on the NDVI scale, mapping each endmember's NDVI through the same two
    endpoints as the model-free per-pixel estimate, so the two are commensurable
    by construction and any difference is attributable to the unmixing rather
    than to the convention;
  - by an exact FCLS decomposition of each endmember onto a three-material
    basis, optionally with a photometric-shade axis so that brightness
    differences are absorbed by shade rather than by whichever material can
    darken the red.

The spread between the two is reported rather than resolved, because it bounds
how precisely an unsupervised chain can state a cover fraction at all. That
spread is dominated by the purity of the *abundant* class: a vegetation content
of a few per cent on an endmember covering two thirds of the scene contributes
more to the vegetated total than all four vegetated endmembers together.

Usage:
    uv run python 12_material_cover.py --input <scene>.bip.hdr
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import ListedColormap
from scipy import ndimage

sys.path.insert(0, str(Path(__file__).resolve().parent))
from algadron_hsi.io import open_cube
from algadron_hsi.paths import endmembers_path
from algadron_hsi.perf import stage_timer
from algadron_hsi.separability import min_pairwise_angle
from algadron_hsi.unmixing import fcls, reconstruction_residual
from algadron_hsi import viz

_REF_DIR = Path(__file__).resolve().parent / "algadron_hsi" / "reference_signatures"

MATERIALS = ("vegetation", "sediment", "water")

# Names carried through from stage 04's descriptors, plus the supplied vertex.
NAMES_7 = ["green algae", "mixed vegetated 1", "mixed vegetated 2",
           "mixed vegetated 3", "sediment", "bright substrate", "foam"]
WATER_NAME = "standing water"
COLORS_8 = ["#2ca02c", "#8c564b", "#d62728", "#e377c2",
            "#e0c068", "#9edae5", "#f5f5f5", "#1f77b4"]


def ndvi_of(spectra: np.ndarray, wavelengths: np.ndarray) -> np.ndarray:
    """NDVI of each row of `spectra`, from the bands nearest 800 and 670 nm."""
    nir = spectra[:, int(np.argmin(np.abs(wavelengths - 800.0)))]
    red = spectra[:, int(np.argmin(np.abs(wavelengths - 670.0)))]
    return (nir - red) / (nir + red + 1e-9)


def scene_index_maps(cube) -> tuple[np.ndarray, np.ndarray]:
    """NDVI and 800 nm reflectance for the whole scene, in one blocked pass."""
    ndvi = np.full((cube.n_rows, cube.n_cols), np.nan, dtype=np.float32)
    nir = np.full((cube.n_rows, cube.n_cols), np.nan, dtype=np.float32)
    i800 = cube.band_index(800.0)
    i670 = cube.band_index(670.0)
    for rsl, block in cube.iter_blocks():
        mask = cube.valid_mask(block)
        v = np.full(block.shape[0], np.nan, dtype=np.float32)
        n = np.full(block.shape[0], np.nan, dtype=np.float32)
        near, red = block[mask, i800], block[mask, i670]
        v[mask] = (near - red) / (near + red + 1e-9)
        n[mask] = near
        rows = rsl.stop - rsl.start
        ndvi[rsl] = v.reshape(rows, cube.n_cols)
        nir[rsl] = n.reshape(rows, cube.n_cols)
    return ndvi, nir


def material_basis(cube, ndvi: np.ndarray, nir: np.ndarray, n_sample: int = 3000
                   ) -> tuple[np.ndarray, dict]:
    """Three material spectra taken from the scene, and how each was selected.

    Vegetation and water are selected by *extremity*: pure pixels of both exist,
    they are simply rare, and the tail of the NDVI and the near-infrared
    distributions isolates them. Sediment is selected by *prevalence* instead,
    as the median of the modal brightness band among low-NDVI pixels. Taking the
    brightest bare pixels would anchor the sediment axis on specular glint, the
    deployed reflectance panel and dry shell hash, all far brighter than the sand
    that covers most of the surface; the linear model would then need a dark
    component to reach ordinary sand, and would attribute a third of the scene to
    water. On a surface that is nine tenths bare, the modal bare spectrum is the
    better estimate of a pure one.
    """
    valid = np.isfinite(ndvi)
    flat_ndvi, flat_nir = ndvi.ravel(), nir.ravel()
    flat_valid = valid.ravel()
    rng = np.random.default_rng(0)

    veg_cut = float(np.nanpercentile(ndvi[valid], 99.9))
    bare = flat_valid & (flat_ndvi < 0.1)
    lo, hi = np.nanpercentile(np.where(bare, flat_nir, np.nan), [45, 55])

    # Water is dark in the near-infrared, but so is shadowed algal canopy, and on
    # one of the two blocks the darkest pixels in the scene are exactly that: the
    # unconstrained selection returns a spectrum of NDVI +0.45, which is
    # vegetation. Water absorbs across the red as well as the near-infrared, so
    # its NDVI is near zero, and requiring that of the candidates keeps the axis
    # on the intended material rather than on whatever happens to be darkest.
    water_candidates = flat_valid & (flat_ndvi < 0.15)
    wat_cut = float(np.nanpercentile(np.where(water_candidates, flat_nir, np.nan),
                                     0.1))

    selections = {
        "vegetation": np.flatnonzero(flat_valid & (flat_ndvi > veg_cut)),
        "sediment": np.flatnonzero(bare & (flat_nir >= lo) & (flat_nir <= hi)),
        "water": np.flatnonzero(water_candidates & (flat_nir < wat_cut)),
    }
    spectra, provenance = [], {}
    for name in MATERIALS:
        idx = selections[name]
        if idx.size > n_sample:
            idx = rng.choice(idx, n_sample, replace=False)
        rows, cols = np.divmod(np.sort(idx), cube.n_cols)
        gathered = np.stack([np.asarray(cube._memmap[r, c], dtype=np.float32)
                             for r, c in zip(rows, cols)])
        spectra.append(np.median(gathered, axis=0))
        provenance[name] = {"n_selected": int(selections[name].size),
                            "n_used": int(idx.size)}
    provenance["cuts"] = {"ndvi_veg": veg_cut, "nir_water": wat_cut,
                          "nir_sediment_band": [float(lo), float(hi)]}
    return np.stack(spectra), provenance


def solve_scene(cube, endmembers: np.ndarray, abundance_out: Path,
                residual_out: Path) -> dict:
    """Streaming exact FCLS for one endmember set, written straight to disk."""
    p = endmembers.shape[0]
    abundance = np.lib.format.open_memmap(
        abundance_out, mode="w+", dtype=np.float32,
        shape=(cube.n_rows, cube.n_cols, p))
    residual = np.lib.format.open_memmap(
        residual_out, mode="w+", dtype=np.float32,
        shape=(cube.n_rows, cube.n_cols))
    totals = np.zeros(p)
    n_valid = 0
    res_sum = 0.0
    res_above_half = 0
    for rsl, block in cube.iter_blocks():
        mask = cube.valid_mask(block)
        a = np.full((block.shape[0], p), np.nan, dtype=np.float32)
        r = np.full(block.shape[0], np.nan, dtype=np.float32)
        if mask.any():
            solved = fcls(block[mask], endmembers, method="exact")
            a[mask] = solved
            r[mask] = reconstruction_residual(block[mask], endmembers, solved)
            totals += solved.sum(axis=0)
            n_valid += int(mask.sum())
            res_sum += float(r[mask].sum())
            res_above_half += int((r[mask] > 0.5).sum())
        rows = rsl.stop - rsl.start
        abundance[rsl] = a.reshape(rows, cube.n_cols, p)
        residual[rsl] = r.reshape(rows, cube.n_cols)
    abundance.flush()
    residual.flush()
    return {"totals": totals, "n_valid": n_valid,
            "mean_residual": res_sum / max(n_valid, 1),
            "frac_residual_above_half": res_above_half / max(n_valid, 1)}


def composition(endmembers: np.ndarray, basis: np.ndarray, shade: bool
                ) -> tuple[np.ndarray, np.ndarray]:
    """Material composition of every endmember, and how well the basis fits it.

    With `shade` the basis carries an extra all-zero column, which under the
    sum-to-one constraint lets the fit scale a material's brightness freely
    instead of borrowing a darker material to do it.
    """
    full = np.vstack([basis, np.zeros((1, basis.shape[1]))]) if shade else basis
    weights = fcls(endmembers.astype(np.float32), full.astype(np.float32),
                   method="exact")
    fit = reconstruction_residual(endmembers, full, weights)
    physical = weights[:, :len(MATERIALS)]
    physical = physical / np.maximum(physical.sum(axis=1, keepdims=True), 1e-9)
    return physical, fit


def hard_map(abundance, min_abundance: float, min_area_px: int,
             block_rows: int = 512) -> np.ndarray:
    """Maximum-abundance labels, morphologically refined, streamed by row-block."""
    n_rows, n_cols, p = abundance.shape
    labels = np.full((n_rows, n_cols), -1, dtype=np.int8)
    for r0 in range(0, n_rows, block_rows):
        r1 = min(r0 + block_rows, n_rows)
        chunk = np.asarray(abundance[r0:r1])
        dominant = np.nanmax(chunk, axis=2)
        best = np.argmax(np.nan_to_num(chunk, nan=-1.0), axis=2).astype(np.int8)
        best[~np.isfinite(dominant) | (dominant < min_abundance)] = -1
        labels[r0:r1] = best
    refined = labels.copy()
    for j in range(p):
        cls = labels == j
        cls = ndimage.binary_opening(ndimage.binary_closing(cls))
        lab, n = ndimage.label(cls)
        if n:
            sizes = ndimage.sum(np.ones_like(lab), lab, index=np.arange(1, n + 1))
            cls[np.isin(lab, np.where(sizes < min_area_px)[0] + 1)] = False
        refined[cls] = j
        refined[(labels == j) & ~cls] = -1
    return refined


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True)
    parser.add_argument("--output-dir", default="../mdpi-report/figures")
    parser.add_argument("--min-abundance", type=float, default=0.5)
    parser.add_argument("--min-area-px", type=int, default=25)
    parser.add_argument("--ndvi-threshold", type=float, default=0.25)
    parser.add_argument("--shade", action="store_true", default=True,
                        help="include a photometric-shade axis in the basis")
    args = parser.parse_args()

    viz.use_paper_style()
    out = Path(args.output_dir)
    cube = open_cube(args.input)
    key = cube.scene_key
    pixel_area = cube.pixel_area

    with stage_timer("12_material_cover", out, key):
        endmembers = np.load(endmembers_path(out, cube))
        p0 = endmembers.shape[0]
        names = NAMES_7[:p0] + [WATER_NAME]

        ndvi, nir = scene_index_maps(cube)
        valid = np.isfinite(ndvi)
        n_valid = int(valid.sum())
        basis, provenance = material_basis(cube, ndvi, nir)
        basis_ndvi = ndvi_of(basis, cube.wavelengths)
        sed_ndvi, veg_ndvi = float(basis_ndvi[1]), float(basis_ndvi[0])
        print(f"[12] {key}: {n_valid} surveyed pixels")
        for name, spec in zip(MATERIALS, basis):
            print(f"[12]   {name:11s} NDVI {ndvi_of(spec[None], cube.wavelengths)[0]:+.3f}"
                  f"  NIR800 {spec[cube.band_index(800)]:.3f}"
                  f"  n={provenance[name]['n_selected']}")

        # ── The model-free references, on the surveyed mask ──────────────────
        nv = ndvi[valid]
        ndvi_hard = float((nv >= args.ndvi_threshold).mean())
        f_pixel = np.clip((nv - sed_ndvi) / (veg_ndvi - sed_ndvi), 0.0, 1.0)
        ndvi_subpixel = float(f_pixel.mean())
        print(f"[12] model-free vegetated cover: hard NDVI >= "
              f"{args.ndvi_threshold:g} {100 * ndvi_hard:.2f}%, "
              f"two-endpoint {100 * ndvi_subpixel:.2f}%")

        # ── Augment with the vertex the search cannot find, and re-solve ─────
        augmented = np.vstack([endmembers, basis[2][None, :]]).astype(np.float32)
        angle_before = min_pairwise_angle(endmembers, cube.wavelengths,
                                          metric="vnir").min()
        angle_after = min_pairwise_angle(augmented, cube.wavelengths,
                                         metric="vnir").min()
        print(f"[12] minimum pairwise angle: {angle_before:.1f} deg before, "
              f"{angle_after:.1f} deg after augmentation")

        runs = {}
        for tag, matrix in (("p7", endmembers.astype(np.float32)),
                            ("p8", augmented)):
            suffix = "" if tag == "p7" else "_water"
            stats = solve_scene(
                cube, matrix,
                out / f"abundance12{suffix}_{key}.npy",
                out / f"residual12{suffix}_{key}.npy")
            runs[tag] = {"matrix": matrix, **stats}
            print(f"[12] {tag}: mean residual {stats['mean_residual']:.4f}, "
                  f"pixels with residual > 0.5 "
                  f"{100 * stats['frac_residual_above_half']:.2f}%")

        # ── Composition-resolved cover, both conventions, both endmember sets ─
        with open(out / f"table12_cover_{key}.csv", "w", newline="",
                  encoding="utf-8") as fh:
            writer = csv.writer(fh)
            writer.writerow(["endmember_set", "endmember", "name", "endmember_ndvi",
                             "abundance_cover_pct", "veg_fraction_ndvi_scale",
                             "veg_fraction_spectral", "sediment_fraction_spectral",
                             "water_fraction_spectral", "basis_fit_residual"])
            summary = {}
            for tag, run in runs.items():
                matrix, totals = run["matrix"], run["totals"]
                em_ndvi = ndvi_of(matrix, cube.wavelengths)
                f_ndvi = np.clip((em_ndvi - sed_ndvi) / (veg_ndvi - sed_ndvi), 0.0, 1.0)
                comp, fit = composition(matrix, basis, args.shade)
                for j in range(matrix.shape[0]):
                    writer.writerow([tag, j, names[j], f"{em_ndvi[j]:.4f}",
                                     f"{100 * totals[j] / n_valid:.3f}",
                                     f"{f_ndvi[j]:.4f}", f"{comp[j, 0]:.4f}",
                                     f"{comp[j, 1]:.4f}", f"{comp[j, 2]:.4f}",
                                     f"{fit[j]:.4f}"])
                summary[tag] = {
                    "ndvi_scale": float((f_ndvi * totals).sum()) / n_valid,
                    "spectral": float((comp[:, 0] * totals).sum()) / n_valid,
                    "water_spectral": float((comp[:, 2] * totals).sum()) / n_valid,
                    "footprint": float(totals[em_ndvi > 0.2].sum()) / n_valid,
                    "totals": totals, "f_ndvi": f_ndvi, "comp": comp,
                }
                print(f"[12] {tag} vegetated cover: footprint "
                      f"{100 * summary[tag]['footprint']:.2f}%, NDVI-scale "
                      f"{100 * summary[tag]['ndvi_scale']:.2f}%, spectral "
                      f"{100 * summary[tag]['spectral']:.2f}%")

        with open(out / f"table12_reconciliation_{key}.csv", "w", newline="",
                  encoding="utf-8") as fh:
            writer = csv.writer(fh)
            writer.writerow(["estimate", "vegetated_cover_pct", "area_m2"])
            rows = [
                ("NDVI >= threshold, model-free", ndvi_hard),
                ("NDVI two-endpoint sub-pixel, model-free", ndvi_subpixel),
                ("p=7 endmember footprint", summary["p7"]["footprint"]),
                ("p=7 composition-resolved, NDVI scale", summary["p7"]["ndvi_scale"]),
                ("p=7 composition-resolved, spectral", summary["p7"]["spectral"]),
                ("p=8 endmember footprint", summary["p8"]["footprint"]),
                ("p=8 composition-resolved, NDVI scale", summary["p8"]["ndvi_scale"]),
                ("p=8 composition-resolved, spectral", summary["p8"]["spectral"]),
            ]
            for label, value in rows:
                writer.writerow([label, f"{100 * value:.2f}",
                                 f"{value * n_valid * pixel_area:.1f}"])

        # ── Figures for the corrected decomposition ──────────────────────────
        abundance8 = np.load(out / f"abundance12_water_{key}.npy", mmap_mode="r")
        residual8 = np.load(out / f"residual12_water_{key}.npy", mmap_mode="r")
        residual7 = np.load(out / f"residual12_{key}.npy", mmap_mode="r")
        p8 = abundance8.shape[2]

        ncols = 4
        nrows = int(np.ceil(p8 / ncols))
        fig, axes = plt.subplots(nrows, ncols, figsize=(3 * ncols, 2.6 * nrows))
        for j in range(p8):
            ax = axes.ravel()[j]
            im = ax.imshow(viz.for_display(abundance8[:, :, j]), cmap="magma",
                           vmin=0, vmax=1)
            ax.set_title(names[j], fontsize=8)
            ax.set_axis_off()
            fig.colorbar(im, ax=ax, fraction=0.046, pad=0.02)
        for j in range(p8, nrows * ncols):
            axes.ravel()[j].set_axis_off()
        viz.save(fig, out / f"fig14_abundance_water_{key}.png")

        labels8 = hard_map(abundance8, args.min_abundance, args.min_area_px)
        fig, ax = plt.subplots(figsize=(6, 5))
        shown = viz.for_display(labels8)
        ax.imshow(np.ma.masked_where(shown < 0, shown),
                  cmap=ListedColormap(COLORS_8[:p8]), vmin=0, vmax=p8 - 1)
        ax.set_axis_off()
        ax.legend(handles=[plt.Line2D([0], [0], marker="s", ls="",
                                      markerfacecolor=c, markeredgecolor="k",
                                      label=n)
                           for n, c in zip(names, COLORS_8[:p8])],
                  loc="lower right", fontsize=7, frameon=True)
        viz.save(fig, out / f"fig15_classification_water_{key}.png")

        fig, axes = plt.subplots(1, 3, figsize=(11, 3.4))
        top = float(np.nanpercentile(residual7[np.isfinite(residual7)], 99))
        for ax, arr, title in ((axes[0], residual7, "Without a water endmember"),
                               (axes[1], residual8, "With a water endmember")):
            im = ax.imshow(viz.for_display(arr), cmap="inferno", vmin=0, vmax=top)
            ax.set_title(title, fontsize=9)
            ax.set_axis_off()
            fig.colorbar(im, ax=ax, fraction=0.046, pad=0.02)
        r7 = residual7[np.isfinite(residual7)][::37]
        r8 = residual8[np.isfinite(residual8)][::37]
        axes[2].hist(r7, bins=80, histtype="step", lw=1.3, color="#b2182b",
                     label=f"p = {p0}, mean {runs['p7']['mean_residual']:.3f}")
        axes[2].hist(r8, bins=80, histtype="step", lw=1.3, color="#1f6f43",
                     label=f"p = {p8}, mean {runs['p8']['mean_residual']:.3f}")
        axes[2].axvline(0.5, color="k", ls=":", lw=0.8)
        axes[2].set_xlabel(r"$\|x - Ma\|_2 / \|x\|_2$")
        axes[2].set_ylabel("pixels")
        axes[2].legend(fontsize=7)
        axes[2].set_title("Residual distribution", fontsize=9)
        viz.save(fig, out / f"fig16_residual_closure_{key}.png")

        # ── Reconciliation bar chart ────────────────────────────────────────
        fig, ax = plt.subplots(figsize=(6.2, 3.2))
        labels = ["NDVI\nthreshold", "NDVI\nsub-pixel", "p = 7\nfootprint",
                  "p = 7\nresolved", "p = 8\nfootprint", "p = 8\nresolved"]
        values = [100 * ndvi_hard, 100 * ndvi_subpixel,
                  100 * summary["p7"]["footprint"],
                  100 * summary["p7"]["ndvi_scale"],
                  100 * summary["p8"]["footprint"],
                  100 * summary["p8"]["ndvi_scale"]]
        colors = ["#666666", "#666666", "#b2182b", "#ef8a62", "#67a9cf", "#1f6f43"]
        bars = ax.bar(labels, values, color=colors)
        for bar, value in zip(bars, values):
            ax.text(bar.get_x() + bar.get_width() / 2, value + 0.4,
                    f"{value:.1f}", ha="center", fontsize=7.5)
        ax.axhspan(100 * min(ndvi_hard, ndvi_subpixel),
                   100 * max(ndvi_hard, ndvi_subpixel),
                   color="#666666", alpha=0.15, zorder=0)
        ax.set_ylabel("vegetated cover (% of surveyed area)")
        ax.set_ylim(0, max(values) * 1.18)
        viz.save(fig, out / f"fig17_reconciliation_{key}.png")

        with open(out / f"table12_provenance_{key}.json", "w",
                  encoding="utf-8") as fh:
            json.dump({"basis_provenance": provenance,
                       "ndvi_endpoints": {"sediment": sed_ndvi,
                                          "vegetation": veg_ndvi},
                       "min_pairwise_angle_deg": {"p7": float(angle_before),
                                                  "p8": float(angle_after)},
                       "residual": {t: {"mean": r["mean_residual"],
                                        "frac_above_half":
                                            r["frac_residual_above_half"]}
                                    for t, r in runs.items()}}, fh, indent=2)


if __name__ == "__main__":
    main()
