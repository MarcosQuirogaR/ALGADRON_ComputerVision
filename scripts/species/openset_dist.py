"""Distributions of the open-set distance d2 (data for the open-set figure).

Lab: d2 of held-out pixels (leave-one-visit-out, unflagged training), split into
correct and wrong predictions, as in beach.calibrate_threshold.
Beach: d2 and NDVI of a random sample of vegetated pixels per block
(same sampling seed as beach_purity.py).
"""

from __future__ import annotations

import numpy as np

from beach import FLIGHTS, OpenSetModel, make_classifier
from beach_purity import N_SAMPLE, ndvi_of
from classify import N_SP, feature_bands, features, flagged_mask, subsample
from scenes import CACHE
from algadron_hsi.io import open_cube


def run():
    d = np.load(CACHE / "pixels.npz")
    X, cls, scene, keys, wl = d["X"], d["cls"], d["scene"], list(d["scene_keys"]), d["wl"]
    flag = flagged_mask(d["slot"], scene, keys)
    F = features(X, feature_bands(wl))
    principal = [keys.index(k) for k in ("V01", "V02", "V03", "V04", "V05")]
    c = np.where(flag, 99, cls)
    ok, bad = [], []
    for v in principal:
        tr = subsample(np.nonzero((c < N_SP) & np.isin(scene, [u for u in principal if u != v]))[0], c, 6000)
        te = np.nonzero((c < N_SP) & (scene == v))[0]
        te = np.random.default_rng(v).choice(te, size=min(8000, len(te)), replace=False)
        m = OpenSetModel(make_classifier()).fit(F[tr], c[tr])
        p, d2 = m.predict(F[te])
        ok.append(d2[p == c[te]]); bad.append(d2[p != c[te]])
    out = {"lab_ok": np.concatenate(ok), "lab_bad": np.concatenate(bad)}
    print("recomputed 99th pct", np.percentile(out["lab_ok"], 99))
    rng = np.random.default_rng(1)
    for name, hdr in FLIGHTS.items():
        cmap = np.load(CACHE / f"beach_{name}_classes.npy")
        d2map = np.load(CACHE / f"beach_{name}_d2.npy")
        cube = open_cube(hdr)
        rr, cc = np.nonzero(cmap > 0)
        pick = rng.choice(len(rr), size=min(N_SAMPLE, len(rr)), replace=False)
        o = np.argsort(rr[pick]); r_, c_ = rr[pick][o], cc[pick][o]
        S = np.asarray(cube._memmap[r_, c_, :], dtype=np.float32)
        out[f"{name}_d2"] = d2map[r_, c_]
        out[f"{name}_ndvi"] = ndvi_of(S, cube.wavelengths)
    np.savez(CACHE / "openset_dist.npz", **out)


if __name__ == "__main__":
    run()
