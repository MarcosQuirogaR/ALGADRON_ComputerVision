"""How the beach species labels behave as pixels become purer.

At 2 cm on an exposed shore most vegetated pixels mix thalli with wet sand and
water. The controlled-plot spectra are pure. This script bins the vegetated
beach pixels by NDVI (a proxy for the vegetated fraction of the pixel) and, in
each bin, reports the share rejected as unknown, the species shares among the
accepted pixels, and the median physical indices of beach_check.py. If the
transfer is limited by mixing, rejection should fall and the indices should
move toward the plot values as NDVI rises.

Reference: the NDVI distribution of the controlled-plot mound pixels.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

from beach import FLIGHTS, UNKNOWN
from beach_check import NAMES, indices
from classify import N_SP, flagged_mask
from scenes import CACHE, PRINCIPAL, SPECIES_CODES

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from algadron_hsi.io import open_cube  # noqa: E402

BINS = [0.25, 0.35, 0.45, 0.55, 0.65, 1.0]
N_SAMPLE = 60000


def ndvi_of(X, wl):
    r = X[:, int(np.argmin(abs(wl - 670)))]
    n = X[:, int(np.argmin(abs(wl - 800)))]
    return (n - r) / (n + r)


def run():
    d = np.load(CACHE / "pixels.npz")
    X, cls, scene, keys, wl = d["X"], d["cls"], d["scene"], list(d["scene_keys"]), d["wl"]
    flag = flagged_mask(d["slot"], scene, keys)
    pr = np.isin(scene, [keys.index(s.key) for s in PRINCIPAL]) & ~flag & (cls < N_SP)
    nd_lab = ndvi_of(X[pr], wl)
    out = {"bins": BINS, "lab_ndvi_pct": {SPECIES_CODES[k]: np.percentile(nd_lab[cls[pr] == k], [5, 25, 50, 75, 95]).round(3).tolist()
                                         for k in range(N_SP)}, "beach": {}}
    rng = np.random.default_rng(1)
    for name, hdr in FLIGHTS.items():
        cmap = np.load(CACHE / f"beach_{name}_classes.npy")
        cube = open_cube(hdr)
        rr, cc = np.nonzero(cmap > 0)
        pick = rng.choice(len(rr), size=min(N_SAMPLE, len(rr)), replace=False)
        order = np.argsort(rr[pick])
        r_, c_ = rr[pick][order], cc[pick][order]
        S = np.asarray(cube._memmap[r_, c_, :], dtype=np.float32)
        lab_ = cmap[r_, c_]
        nd = ndvi_of(S, cube.wavelengths)
        I = indices(S, cube.wavelengths)
        rows = []
        for lo, hi in zip(BINS[:-1], BINS[1:]):
            m = (nd >= lo) & (nd < hi)
            n = int(m.sum())
            if n == 0:
                continue
            acc = m & (lab_ <= N_SP)
            row = {"ndvi": [lo, hi], "n_sample": n,
                   "share_of_vegetated": n / len(nd),
                   "unknown_pct": 100 * float((lab_[m] == UNKNOWN).mean()),
                   "species_pct_of_accepted": {SPECIES_CODES[k]: 100 * float((lab_[acc] == k + 1).mean()) if acc.any() else 0
                                               for k in range(N_SP)},
                   "median_index_all": {nm: float(np.nanmedian(I[m, j])) for j, nm in enumerate(NAMES)}}
            rows.append(row)
            print(name, row)
        out["beach"][name] = rows
    print("lab NDVI percentiles", out["lab_ndvi_pct"])
    (CACHE / "beach_purity.json").write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    run()
