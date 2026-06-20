"""Figure 1 + spectral profile: true-colour orthomosaic and mean reflectance.

Usage:
    uv run python 01_overview.py --input ../data/flight-2/Zona_Captura_27-44_mosaic.bip.hdr
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from algadron_hsi.io import open_cube, sample_valid_pixels
from algadron_hsi.perf import stage_timer
from algadron_hsi import viz


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, help="Path to the .bip.hdr file")
    parser.add_argument("--output-dir", default="../mdpi-report/figures")
    args = parser.parse_args()

    viz.use_paper_style()
    cube = open_cube(args.input)
    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)

    with stage_timer("01_overview", out, cube.scene_key):
        # ── True-colour composite (Fig. 1) ──────────────────────────────────
        bands = cube.read_bands([651, 550, 449])
        rgb = np.dstack([viz.stretch(bands[wl]) for wl in (651, 550, 449)])
        rgb[(bands[550] == 0) & (bands[651] == 0)] = 1.0

        fig, ax = plt.subplots(figsize=(6, 5))
        ax.imshow(viz.for_display(rgb))
        ax.set_title("True-colour orthomosaic (R=651, G=550, B=449 nm)")
        ax.set_axis_off()
        viz.save(fig, out / "fig01_overview.png")

        # ── Mean spectral profile with ±1σ envelope ─────────────────────────
        pixels = sample_valid_pixels(cube, max_pixels=200_000)
        mean = pixels.mean(axis=0)
        std = pixels.std(axis=0)
        cv = std / (np.abs(mean) + 1e-6)

        fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(6, 5), sharex=True,
                                       gridspec_kw={"height_ratios": [3, 1]})
        ax1.plot(cube.wavelengths, mean, color="#d9700a", label="mean reflectance")
        ax1.fill_between(cube.wavelengths, mean - std, mean + std,
                         color="#d9700a", alpha=0.2, label="±1σ")
        ax1.axvspan(690, 750, color="green", alpha=0.08)
        ax1.set_ylabel("reflectance")
        ax1.legend(loc="upper left", frameon=False)
        ax1.set_title(f"Scene spectral profile (n={pixels.shape[0]:,} pixels)")

        ax2.plot(cube.wavelengths, cv, color="#444")
        ax2.set_ylabel("CV")
        ax2.set_xlabel("wavelength (nm)")
        viz.save(fig, out / "fig01b_spectral_profile.png")

    print(f"[01] overview + spectral profile written to {out}")


if __name__ == "__main__":
    main()
