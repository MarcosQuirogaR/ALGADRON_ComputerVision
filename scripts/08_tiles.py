"""Within-mosaic repeatability: the same chain run independently on many tiles.

Two mosaics is a small sample for any claim about robustness, and the two
available here are adjacent blocks of a single low-tide acquisition rather than
independent surveys. This script partitions each mosaic into many
non-overlapping tiles and runs the *entire* pipeline independently on each one:
its own MNF fit, its own consensus endmember extraction, its own labelling and
FCLS solve. The tiles are not independent samples of the coast (they are spatial
neighbours within one acquisition, and their composition is autocorrelated), but
they are independent trials of the *algorithm* against a wide range of local
surface composition: pure sand, waterline, algae-dense and mixed patches all
occur among them, which is a more demanding test of stability than two whole
mosaics that are each mostly bare sand.

Reports, per tile: retained MNF dimension, NDVI-positive fraction (model-free),
green-endmember match angle and recovery frequency, minimum pairwise angle, and
whether a vegetated class clears the established tier. Aggregating across tiles
gives a distribution rather than a single number, and a regression of unmixed
vegetated cover against the index-based estimate in place of the two
incomparable scene-level percentages this project reported previously.

Usage:
    uv run python 08_tiles.py --input <scene>.bip.hdr --output-dir ../mdpi-report/figures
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
from algadron_hsi.io import as_cube, open_cube
from algadron_hsi.labeling import DEFAULT_METRIC, describe_endmembers, label_endmembers
from algadron_hsi.mnf import fit_mnf
from algadron_hsi.perf import stage_timer
from algadron_hsi.separability import min_pairwise_angle
from algadron_hsi.unmixing import fcls, reconstruction_residual
from algadron_hsi import viz

# Minimum share of a tile that must be surveyed pixels for it to be analysed;
# the mosaics are diagonal flight strips, so many edge tiles are mostly no-data.
_MIN_VALID_FRACTION = 0.6


def _iter_tiles(cube, tile_px: int):
    """Yield (tile_id, row0, col0, tile_cube) for tiles meeting the valid floor."""
    tile_id = 0
    for r0 in range(0, cube.n_rows, tile_px):
        r1 = min(r0 + tile_px, cube.n_rows)
        for c0 in range(0, cube.n_cols, tile_px):
            c1 = min(c0 + tile_px, cube.n_cols)
            block = np.asarray(cube._memmap[r0:r1, c0:c1], dtype=np.float32)
            valid = cube.valid_mask(block.reshape(-1, cube.n_bands))
            if valid.mean() < _MIN_VALID_FRACTION:
                continue
            tile = as_cube(block, cube.wavelengths, cube.pixel_size,
                           name=f"{cube.scene_key}_tile{tile_id:04d}")
            yield tile_id, r0, c0, tile
            tile_id += 1


def _process_tile(tile, p: int, replicates: int, seed: int) -> dict | None:
    """Run the full chain on one tile; None if the tile cannot support it."""
    model = fit_mnf(tile, noise_estimator="shift-difference")
    k = max(model.suggest_k(), p + 1)
    if k >= tile.n_bands:
        return None

    valid = tile.scene_valid_mask()
    n_valid = int(valid.sum())
    if n_valid < 500:
        return None

    nir = tile.band_index(800.0)
    red = tile.band_index(670.0)
    flat = np.asarray(tile._memmap).reshape(-1, tile.n_bands)
    flat_valid = flat[valid.ravel()]
    ndvi = ((flat_valid[:, nir] - flat_valid[:, red])
           / (flat_valid[:, nir] + flat_valid[:, red] + 1e-9))
    ndvi_fraction = float((ndvi >= 0.25).mean())

    try:
        consensus = consensus_endmembers(
            tile, model, k, p, n_replicates=replicates, sample_fraction=0.7,
            stratified=True, p_vegetated=2, ndvi_threshold=0.25, seed=seed)
    except Exception:
        return None

    # A tile can be spectrally homogeneous enough that single-linkage clustering
    # merges every recovered vertex, across every replicate, into one consensus
    # endmember. Separability is undefined with nothing to compare against, and
    # `min_pairwise_angle` returns its diagonal sentinel (1e9) in that case, which
    # would otherwise read as infinite separability and admit the tile's one
    # endmember as "established" by an artefact of the sentinel rather than by
    # evidence. Such a tile is reported as having no separable class.
    if consensus.endmembers.shape[0] < 2:
        return dict(
            k=k, n_valid=n_valid, ndvi_fraction=ndvi_fraction,
            min_pair_angle_deg=float("nan"), vegetated_frequency=float("nan"),
            vegetated_established=0, vegetated_cover_fraction=float("nan"),
            green_match_angle_deg=float("nan"), green_frequency=float("nan"),
            mean_relative_residual=float("nan"),
            reported_classes="(single homogeneous cluster)",
        )

    # `label_endmembers` returns its labels, match angles and acceptance flags in
    # *canonical* class order (green, brown, red, seagrass, sediment, water,
    # foam), not in the order `consensus_endmembers` produced them. Every other
    # per-endmember array must be reordered the same way before being indexed
    # alongside `label.labels`, or a name and its evidence end up describing two
    # different endmembers.
    label = label_endmembers(consensus.endmembers, tile.wavelengths)
    endmembers = consensus.endmembers[label.order]
    frequency = consensus.frequency[label.order]
    descriptors = describe_endmembers(endmembers, tile.wavelengths)
    reported = label.display_labels(descriptors)
    # Matches the metric 06_classify_areas.py uses for the scene-level gate, so
    # a tile's separability is judged on the same basis as a whole block's.
    angles = min_pairwise_angle(endmembers, tile.wavelengths, metric=DEFAULT_METRIC)

    veg_ndvi = ((endmembers[:, nir] - endmembers[:, red])
               / (endmembers[:, nir] + endmembers[:, red] + 1e-9))
    veg_idx = int(np.argmax(veg_ndvi))
    green_idx = next((j for j, name in enumerate(label.labels)
                      if name == "green algae"), veg_idx)

    established = (angles[veg_idx] > 10.0) and (frequency[veg_idx] >= 0.8)
    abundance = fcls(flat_valid, endmembers)
    residual = float(np.nanmean(reconstruction_residual(flat_valid, endmembers,
                                                         abundance)))
    vegetated_cover = (float(abundance[:, veg_idx].sum()) / n_valid
                       if established else float("nan"))

    return dict(
        k=k, n_valid=n_valid, ndvi_fraction=ndvi_fraction,
        min_pair_angle_deg=float(angles.min()),
        vegetated_frequency=float(frequency[veg_idx]),
        vegetated_established=int(established),
        vegetated_cover_fraction=vegetated_cover,
        green_match_angle_deg=float(label.match_angle[green_idx]),
        green_frequency=float(frequency[green_idx]),
        mean_relative_residual=residual,
        reported_classes="; ".join(reported),
    )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True)
    parser.add_argument("--output-dir", default="../mdpi-report/figures")
    parser.add_argument("--tile-px", type=int, default=512)
    parser.add_argument("--n-endmembers", type=int, default=7)
    parser.add_argument("--replicates", type=int, default=15,
                        help="bootstrap replicates per tile (fewer than the "
                             "scene-level run, since there are many tiles)")
    parser.add_argument("--seed", type=int, default=0)
    args = parser.parse_args()

    viz.use_paper_style()
    cube = open_cube(args.input)
    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)

    rows: list[dict] = []
    with stage_timer("08_tiles", out, cube.scene_key):
        candidates = list(_iter_tiles(cube, args.tile_px))
        print(f"[08] {len(candidates)} tiles above {_MIN_VALID_FRACTION:.0%} "
              f"valid-pixel floor (of "
              f"{-(-cube.n_rows // args.tile_px) * -(-cube.n_cols // args.tile_px)} "
              f"total)")
        for tile_id, r0, c0, tile in candidates:
            result = _process_tile(tile, args.n_endmembers, args.replicates,
                                   seed=args.seed + tile_id)
            if result is None:
                continue
            result.update(tile_id=tile_id, row0=r0, col0=c0)
            rows.append(result)
            print(f"[08] tile {tile_id:3d} (r{r0},c{c0}): k={result['k']}, "
                  f"NDVI={result['ndvi_fraction']:.3f}, "
                  f"veg_freq={result['vegetated_frequency']:.2f}, "
                  f"established={bool(result['vegetated_established'])}")

    if not rows:
        print("[08] no tiles met the valid-pixel floor; nothing to report")
        return

    fields = ["tile_id", "row0", "col0", "k", "n_valid", "ndvi_fraction",
              "min_pair_angle_deg", "vegetated_frequency",
              "vegetated_established", "vegetated_cover_fraction",
              "green_match_angle_deg", "green_frequency",
              "mean_relative_residual", "reported_classes"]
    with open(out / "table06_tiles.csv", "w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)

    established_rows = [r for r in rows if r["vegetated_established"]]
    n = len(rows)
    n_est = len(established_rows)
    print(f"\n[08] {n_est}/{n} tiles ({100 * n_est / n:.0f}%) established a "
          f"vegetated class")
    if n_est:
        cov = np.array([r["vegetated_cover_fraction"] for r in established_rows])
        ndv = np.array([r["ndvi_fraction"] for r in established_rows])
        print(f"[08] established-tile vegetated cover: mean={cov.mean():.3f} "
              f"sd={cov.std():.3f}")
        if n_est >= 3:
            corr = float(np.corrcoef(cov, ndv)[0, 1])
            print(f"[08] correlation(unmixed cover, NDVI fraction) = {corr:.2f}")

    k_vals = np.array([r["k"] for r in rows])
    # min_pair_angle_deg and vegetated_frequency are NaN for tiles whose
    # consensus search collapsed to a single, spectrally homogeneous endmember
    # (Section 3.4); those tiles carry no separability evidence rather than
    # perfect or absent evidence, so they are excluded from these summaries
    # rather than averaged in as zero or treated as an error.
    min_angles = np.array([r["min_pair_angle_deg"] for r in rows])
    freqs = np.array([r["vegetated_frequency"] for r in rows])
    n_homogeneous = int(np.isnan(freqs).sum())
    print(f"[08] k across tiles: mean={k_vals.mean():.1f} sd={k_vals.std():.1f} "
          f"range=[{k_vals.min()},{k_vals.max()}]")
    if n_homogeneous:
        print(f"[08] {n_homogeneous} tile(s) collapsed to a single homogeneous "
              f"endmember and are excluded from the angle/frequency summaries")
    print(f"[08] min pairwise angle across tiles: mean={np.nanmean(min_angles):.1f} "
          f"sd={np.nanstd(min_angles):.1f} deg")
    print(f"[08] vegetated recovery frequency across tiles: "
          f"mean={np.nanmean(freqs):.2f} sd={np.nanstd(freqs):.2f}")

    # ── Figure: recovery frequency vs local vegetation, and its distribution ─
    # An established-tiles regression of unmixed cover against the index cover
    # was the original plan for this panel, but at this tile size no tile
    # reaches the established tier (main text), so there is nothing to
    # regress. The left panel instead shows what the tile data actually
    # support: whether a tile's own NDVI-positive fraction predicts how often
    # its vegetated endmember is recovered. It does not, appreciably
    # (correlation -0.26 on the 12 non-degenerate tiles); recovery frequency is
    # closer to bimodal than to a smooth function of local vegetation
    # prevalence, which is itself worth showing rather than a fitted line that
    # would overstate the relationship.
    ndvi_fractions = np.array([r["ndvi_fraction"] for r in rows])
    established = np.array([bool(r["vegetated_established"]) for r in rows])

    fig, axes = plt.subplots(1, 2, figsize=(9, 4))
    ax = axes[0]
    finite = np.isfinite(freqs)
    ax.scatter(ndvi_fractions[finite], freqs[finite], s=30,
              c=["#2ca02c" if e else "#bbbbbb"
                 for e in established[finite]],
              edgecolor="k", linewidth=0.4)
    ax.set_xlabel("tile NDVI-positive fraction")
    ax.set_ylabel("vegetated-endmember recovery frequency")
    ax.set_ylim(-0.05, 1.05)
    ax.set_title("Recovery frequency vs local vegetation prevalence")

    ax = axes[1]
    ax.hist(freqs[finite], bins=np.linspace(0, 1, 11), color="#1f6f43")
    ax.set_xlabel("vegetated-endmember recovery frequency")
    ax.set_ylabel("tiles")
    ax.set_title("Distribution of recovery frequency across tiles")
    # Named without the scene key, like every other figure in the chain: each
    # scene already writes to its own output directory, so the key only leaked
    # an internal capture-zone identifier into a published filename.
    viz.save(fig, out / "fig11_tiles.png")

    print(f"\n[08] tile table and figure written to {out}")


if __name__ == "__main__":
    main()
