"""Label-free consistency checks of the beach species maps.

There are no species labels on the beach, so the maps are checked against
simple, physically interpretable band ratios whose class distributions are
known from the controlled plots:

  GPI  green-peak index  = R555 / ((R490 + R670) / 2)   (chlorophyll-b green peak; high for Ulva)
  BAI  brown-algae index = (R570 - R520) / (R570 + R520) (fucoxanthin absorption at 520 nm)
  NIRS NIR slope         = R860 / R780                    (rising NIR plateau of the thick browns)

For each species we compare the median index of beach pixels assigned to it
with the median and interquartile range of the controlled-plot pixels of the
same species. If the classifier transferred correctly, each beach class should
fall inside the controlled-plot range of its own species, and the ordering of
the species along each index should be preserved. The check uses features the
classifier sees only indirectly and needs no field labels; it can reveal a
gross transfer error but cannot prove a correct one.

Also writes a 2-D histogram of beach vegetated pixels in the GPI-BAI plane.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

from beach import FLIGHTS, UNKNOWN
from classify import N_SP, flagged_mask
from scenes import CACHE, PRINCIPAL, SPECIES_CODES

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from algadron_hsi.io import open_cube  # noqa: E402

N_SAMPLE = 20000


def indices(X, wl):
    b = lambda nm: X[:, int(np.argmin(abs(wl - nm)))]
    with np.errstate(divide="ignore", invalid="ignore"):
        gpi = b(555) / ((b(490) + b(670)) / 2)
        bai = (b(570) - b(520)) / (b(570) + b(520))
        nirs = b(860) / b(780)
    return np.c_[gpi, bai, nirs]


NAMES = ["GPI", "BAI", "NIRS"]


def run():
    d = np.load(CACHE / "pixels.npz")
    X, cls, scene, keys, wl = d["X"], d["cls"], d["scene"], list(d["scene_keys"]), d["wl"]
    flag = flagged_mask(d["slot"], scene, keys)
    pr = np.isin(scene, [keys.index(s.key) for s in PRINCIPAL]) & ~flag
    lab = {}
    I_lab = indices(X, wl)
    for k in range(N_SP):
        I = I_lab[pr & (cls == k)]
        lab[SPECIES_CODES[k]] = {n: np.nanpercentile(I[:, j], [25, 50, 75]).round(4).tolist()
                                 for j, n in enumerate(NAMES)}
    out = {"lab": lab, "beach": {}}
    rng = np.random.default_rng(0)
    for name, hdr in FLIGHTS.items():
        cmap = np.load(CACHE / f"beach_{name}_classes.npy")
        cube = open_cube(hdr)
        mm = cube._memmap
        res = {}
        for c in list(range(1, N_SP + 1)) + [UNKNOWN]:
            rr, cc = np.nonzero(cmap == c)
            if len(rr) == 0:
                continue
            pick = rng.choice(len(rr), size=min(N_SAMPLE, len(rr)), replace=False)
            order = np.argsort(rr[pick])
            r_, c_ = rr[pick][order], cc[pick][order]
            S = np.asarray(mm[r_, c_, :], dtype=np.float32) if mm.ndim == 3 else \
                np.asarray(mm.reshape(cube.n_rows, cube.n_cols, -1)[r_, c_, :], dtype=np.float32)
            I = indices(S, cube.wavelengths)
            key = "unknown" if c == UNKNOWN else SPECIES_CODES[c - 1]
            res[key] = {n: np.nanpercentile(I[:, j], [25, 50, 75]).round(4).tolist() for j, n in enumerate(NAMES)}
            res[key]["n"] = int(len(rr))
            if key != "unknown":
                res[key]["median_inside_lab_iqr"] = {
                    n: bool(lab[key][n][0] <= res[key][n][1] <= lab[key][n][2]) for n in NAMES}
        out["beach"][name] = res
        print(name, json.dumps(res)[:1500])
    print("lab", json.dumps(lab))
    (CACHE / "beach_check.json").write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    run()
