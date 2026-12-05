"""QA figure: RGB of each scene with the slot masks and plan labels overlaid."""

from __future__ import annotations

import json
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import ndimage as ndi

from mounds import STEP, band
from scenes import CACHE, SCENES, SPECIES_COLOURS, cached_quicklook


def rgb_of(q, wl, gain=None):
    rgb = q[..., [band(wl, 640), band(wl, 550), band(wl, 460)]]
    valid = np.isfinite(rgb).all(-1) & (rgb.sum(-1) > 0)
    if gain is None:
        gain = 0.9 / np.nanpercentile(rgb[valid], 99)
    return np.clip(np.nan_to_num(rgb) * gain, 0, 1)


def main(out_png):
    res = json.loads((CACHE / "mounds.json").read_text())
    fig, axs = plt.subplots(1, len(SCENES), figsize=(4.2 * len(SCENES), 14))
    for ax, s in zip(axs, SCENES):
        cube = s.open()
        q = cached_quicklook(s, STEP)
        slots = np.load(CACHE / f"slots_{s.key}.npy")
        tarp = np.load(CACHE / f"tarp_{s.key}.npy")
        ax.imshow(rgb_of(q, cube.wavelengths) ** 0.7)
        fr = res[s.key]["fit"]["frame"]
        mu, nv, ev, south = np.array(fr["origin_m"]), np.array(fr["north"]), np.array(fr["east"]), fr["south_edge_m"]
        for mnd in res[s.key]["mounds"]:
            col = SPECIES_COLOURS[mnd["species_code"]]
            if mnd["present"]:
                ax.contour(slots == mnd["slot"], [0.5], colors=[col], linewidths=1.5)
                y, x = mnd["row"] / STEP, mnd["col"] / STEP
                east = mnd["position"] in "BD"
                ax.text(x + (25 if east else -25), y,
                        f'{mnd["block"][1:]}{mnd["position"]}\n{mnd["species_code"]}', color="w",
                        fontsize=6.5, va="center", ha="left" if east else "right")
            else:
                # predicted position of the empty slot
                cx = res[s.key]["fit"]["col_east_m" if mnd["position"] in "BD" else "col_west_m"]
                p = mu + nv * (mnd["row_along_m"] + south) + ev * (cx + 0.0)
                ax.plot(p[1] / (STEP * 0.01), p[0] / (STEP * 0.01), "x", color="r", ms=8, mew=2)
        rr = np.nonzero(tarp.any(1))[0]
        cc = np.nonzero(tarp.any(0))[0]
        ax.set_ylim(rr.max() + 15, rr.min() - 15)
        ax.set_xlim(cc.min() - 60, cc.max() + 60)
        ax.set_title(f'{s.key} ({s.role}) {res[s.key]["fit"]["n_present"]} mounds')
        ax.axis("off")
    plt.tight_layout()
    plt.savefig(out_png, dpi=70)


if __name__ == "__main__":
    main(sys.argv[1])
