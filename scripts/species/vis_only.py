"""Does a visible-only (pigment) model transfer better than the full 400-900 nm one?

The beach checks show that pigment features (green peak, fucoxanthin trough)
of the purest beach vegetation fall in the plot range of the brown species,
while the near-infrared slope does not: thick piled mounds on a tarp scatter
more in the NIR than thin, wet thalli on sand. This script measures, with the
same LOVO protocol, the species and functional-group accuracy of an SVM that
sees only 400-700 nm, and applies it to the beach at group level.

Group: green = Ulva, Codium (SP1, SP3); brown = Saccorhiza, Gongolaria (SP2, SP4).
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

from beach import FLIGHTS, NDVI_THR, OpenSetModel, UNKNOWN
from classify import N_SP, flagged_mask, metrics, subsample
from scenes import CACHE, SPECIES_CODES

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from algadron_hsi.io import open_cube  # noqa: E402

GROUP = np.array([0, 1, 0, 1])   # 0 green, 1 brown


def vis_pairs(wl, lo=400, hi=700):
    idx = np.nonzero((wl >= lo) & (wl <= hi))[0]
    return [idx[i:i + 2] for i in range(0, len(idx) - 1, 2)]


def feats(X, pairs):
    F = np.stack([X[:, p].mean(1) for p in pairs], 1)
    return (F / F.mean(1, keepdims=True)).astype(np.float32)


def svm():
    from sklearn.pipeline import make_pipeline
    from sklearn.preprocessing import StandardScaler
    from sklearn.svm import SVC
    return make_pipeline(StandardScaler(), SVC(C=10, gamma="scale", random_state=0))


def run():
    d = np.load(CACHE / "pixels.npz")
    X, cls, slot, scene, keys, wl = d["X"], d["cls"], d["slot"], d["scene"], list(d["scene_keys"]), d["wl"]
    flag = flagged_mask(slot, scene, keys)
    pairs = vis_pairs(wl)
    F = feats(X, pairs)
    sp = cls < N_SP
    principal = [keys.index(k) for k in ("V01", "V02", "V03", "V04", "V05")]
    slot_key = scene.astype(np.int32) * 100 + slot
    ys, ps, ks, fs = [], [], [], []
    rng = np.random.default_rng(3)
    for v in principal:
        tr = subsample(np.nonzero(sp & ~flag & np.isin(scene, [u for u in principal if u != v]))[0], cls, 10000)
        te = np.nonzero(sp & (scene == v))[0]
        p = svm().fit(F[tr], cls[tr]).predict(F[te]).astype(int)
        ys.append(cls[te]); ps.append(p); ks.append(slot_key[te]); fs.append(flag[te])
    y, p, k, f = map(np.concatenate, (ys, ps, ks, fs))
    m_all = metrics(y, p, k)
    m_ok = metrics(y[~f], p[~f], k[~f])
    grp_acc = float((GROUP[y[~f]] == GROUP[p[~f]]).mean())
    out = {"n_features": len(pairs), "lovo_species_unflagged": {kk: m_ok[kk] for kk in ("oa", "macro_f1", "kappa", "f1", "mound_acc", "cm")},
           "lovo_species_all": {kk: m_all[kk] for kk in ("oa", "macro_f1", "mound_acc")},
           "lovo_group_acc_unflagged": grp_acc}
    print("VIS-only LOVO", json.dumps(out)[:600])
    # beach application, group level, with open-set rejection calibrated as in beach.py
    from beach import calibrate_threshold
    thr = calibrate_threshold(F, np.where(flag, 99, cls), scene, principal)
    tr = subsample(np.nonzero(sp & ~flag & np.isin(scene, principal))[0], cls, 12000)
    model = OpenSetModel(svm()).fit(F[tr], cls[tr])
    out["d2_threshold"] = thr
    out["beach"] = {}
    i670, i800 = int(np.argmin(abs(wl - 670))), int(np.argmin(abs(wl - 800)))
    for name, hdr in FLIGHTS.items():
        cube = open_cube(hdr)
        cmap = np.zeros((cube.n_rows, cube.n_cols), np.uint8)
        ndv = np.zeros((cube.n_rows, cube.n_cols), np.float32)
        for rsl, block in cube.iter_blocks():
            nr = rsl.stop - rsl.start
            valid = cube.valid_mask(block)
            with np.errstate(invalid="ignore", divide="ignore"):
                nd = (block[:, i800] - block[:, i670]) / (block[:, i800] + block[:, i670])
            veg = valid & (nd >= NDVI_THR)
            if not veg.any():
                continue
            pr_, dd = model.predict(feats(block[veg], pairs))
            code = np.where(dd > thr, UNKNOWN, pr_ + 1).astype(np.uint8)
            flat = np.zeros(len(block), np.uint8); flat[veg] = code
            cmap[rsl] = flat.reshape(nr, -1)
            fl = np.zeros(len(block), np.float32); fl[veg] = nd[veg]
            ndv[rsl] = fl.reshape(nr, -1)
        np.save(CACHE / f"beach_{name}_classes_vis.npy", cmap)
        veg = cmap > 0
        res = {"vegetated": int(veg.sum())}
        for lo in (0.25, 0.65):
            m = veg & (ndv >= lo)
            acc = m & (cmap <= N_SP)
            res[f"ndvi_ge_{lo}"] = {
                "n": int(m.sum()),
                "unknown_pct": 100 * float((cmap[m] == UNKNOWN).mean()),
                "species_pct_of_accepted": {SPECIES_CODES[c]: 100 * float((cmap[acc] == c + 1).mean()) for c in range(N_SP)},
                "brown_pct_of_accepted": 100 * float(np.isin(cmap[acc], [2, 4]).mean()),
            }
        out["beach"][name] = res
        print(name, json.dumps(res))
    (CACHE / "vis_only_results.json").write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    run()
