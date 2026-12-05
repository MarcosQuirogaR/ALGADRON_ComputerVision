"""Extract labelled 1 cm spectra from every mound, plus tarp and soil samples.

Slot masks are found on the 2 cm quicklook (mounds.py); here they are
upsampled to the native 1 cm grid and eroded by EDGE_CM so that only core
pixels, free of mixing with the tarp, carry a species label.

Output: CACHE/pixels.npz with
  X      (n, 300) float32 reflectance
  cls    (n,)  int8  0..3 = SP1..SP4, 4 = tarp, 5 = soil
  slot   (n,)  int16 slot id (1..20) or 0 for background
  scene  (n,)  scene key index into SCENE_KEYS
  rc     (n,2) int32 native row/col
"""

from __future__ import annotations

import json

import numpy as np
from scipy import ndimage as ndi

from mounds import STEP, band, ndvi
from scenes import CACHE, SCENES, SPECIES_CODES, cached_quicklook

EDGE_CM = 3
BG_PER_SCENE = 6000
CLASS_NAMES = SPECIES_CODES + ["tarp", "soil"]
SCENE_KEYS = [s.key for s in SCENES]


def upsample(mask2: np.ndarray, shape) -> np.ndarray:
    up = np.repeat(np.repeat(mask2, STEP, 0), STEP, 1)
    out = np.zeros(shape, up.dtype)
    r, c = min(shape[0], up.shape[0]), min(shape[1], up.shape[1])
    out[:r, :c] = up[:r, :c]
    return out


def gather(cube, rows, cols):
    """Spectra at (rows, cols) read row by row from the memmap (BIP)."""
    order = np.argsort(rows, kind="stable")
    X = np.empty((len(rows), cube.n_bands), np.float32)
    rs = rows[order]
    cs = cols[order]
    mm = cube._memmap
    start = 0
    while start < len(rs):
        r = rs[start]
        stop = np.searchsorted(rs, r, side="right")
        X[order[start:stop]] = mm[r, cs[start:stop]]
        start = stop
    return X


def main():
    res = json.loads((CACHE / "mounds.json").read_text())
    rng = np.random.default_rng(0)
    Xs, cl, sl, sc, rcs = [], [], [], [], []
    summary = {}
    wl0 = SCENES[0].open().wavelengths
    for si, s in enumerate(SCENES):
        cube = s.open()
        assert np.allclose(cube.wavelengths, wl0), f"{s.key}: band centres differ"
        shape = (cube.n_rows, cube.n_cols)
        slots = upsample(np.load(CACHE / f"slots_{s.key}.npy"), shape)
        tarp = upsample(np.load(CACHE / f"tarp_{s.key}.npy"), shape)
        info = {m["slot"]: m for m in res[s.key]["mounds"]}
        n_scene = {}
        for sid, m in info.items():
            if not m["present"]:
                continue
            core = ndi.binary_erosion(slots == sid, iterations=EDGE_CM)
            rr, cc = np.nonzero(core)
            X = gather(cube, rr, cc)
            ok = np.isfinite(X).all(1) & (X.sum(1) != 0)
            k = SPECIES_CODES.index(m["species_code"])
            Xs.append(X[ok]); cl.append(np.full(ok.sum(), k, np.int8))
            sl.append(np.full(ok.sum(), sid, np.int16)); sc.append(np.full(ok.sum(), si, np.int8))
            rcs.append(np.c_[rr[ok], cc[ok]].astype(np.int32))
            n_scene[f'{m["block"]}{m["position"]}'] = int(ok.sum())
        # Background: tarp away from mounds and label cards; soil away from the tarp.
        q = cached_quicklook(s, STEP)
        v2 = ndvi(q, cube.wavelengths)
        any_slot = ndi.binary_dilation(slots > 0, iterations=15)
        tarp_core = ndi.binary_erosion(tarp, iterations=10) & ~any_slot
        far = ~ndi.binary_dilation(tarp, iterations=60)
        valid2 = np.isfinite(q).all(-1) & (q.sum(-1) != 0)
        soil2 = valid2 & (np.nan_to_num(v2, nan=1) < 0.35)
        soil = upsample(soil2, shape) & far
        for k, mask in ((4, tarp_core), (5, soil)):
            rr, cc = np.nonzero(mask)
            pick = rng.choice(len(rr), size=min(BG_PER_SCENE, len(rr)), replace=False)
            X = gather(cube, rr[pick], cc[pick])
            ok = np.isfinite(X).all(1) & (X.sum(1) != 0)
            Xs.append(X[ok]); cl.append(np.full(ok.sum(), k, np.int8))
            sl.append(np.zeros(ok.sum(), np.int16)); sc.append(np.full(ok.sum(), si, np.int8))
            rcs.append(np.c_[rr[pick][ok], cc[pick][ok]].astype(np.int32))
        summary[s.key] = n_scene
        print(s.key, "mounds", len(n_scene), "px", sum(n_scene.values()),
              "median px/mound", int(np.median(list(n_scene.values()))))
    np.savez_compressed(CACHE / "pixels.npz", X=np.concatenate(Xs), cls=np.concatenate(cl),
                        slot=np.concatenate(sl), scene=np.concatenate(sc), rc=np.concatenate(rcs),
                        wl=SCENES[0].open().wavelengths, scene_keys=np.array(SCENE_KEYS))
    (CACHE / "pixels_summary.json").write_text(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()
