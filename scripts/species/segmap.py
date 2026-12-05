"""Full-scene species segmentation maps of the controlled plots.

Every scene is segmented by a model that never saw it: principal scenes by the
leave-one-visit-out model of their own fold, the alternative V01 pass by the
model trained on V02-V05 only. Six classes (four species, tarp, soil) are
predicted on the 2 cm quicklook inside a buffer around the tarp. Pixels whose
open-set distance exceeds the calibrated threshold are left unclassified.

Mound-level scores from these maps (majority over each mound footprint,
using the full-extent masks rather than the eroded cores) are saved too.
"""

from __future__ import annotations

import json

import numpy as np
from scipy import ndimage as ndi

from classify import N_SP, features, feature_bands, flagged_mask, subsample
from mounds import STEP
from scenes import CACHE, SCENES, cached_quicklook

N_CLS = N_SP + 2


def make_model():
    from sklearn.pipeline import make_pipeline
    from sklearn.preprocessing import StandardScaler
    from sklearn.svm import SVC
    return make_pipeline(StandardScaler(), SVC(C=10, gamma="scale", random_state=0))


def run():
    d = np.load(CACHE / "pixels.npz")
    X, cls, scene, keys, wl = d["X"], d["cls"], d["scene"], list(d["scene_keys"]), d["wl"]
    flag = flagged_mask(d["slot"], scene, keys)   # probable mounting deviations: never used for training
    pairs = feature_bands(wl)
    F = features(X, pairs)
    principal = [keys.index(k) for k in ("V01", "V02", "V03", "V04", "V05")]
    res = json.loads((CACHE / "mounds.json").read_text())
    summary = {}
    for si, s in enumerate(SCENES):
        train_vis = [u for u in principal if u != si] if s.role == "principal" else principal[1:]
        tr = subsample(np.nonzero(~flag & np.isin(scene, train_vis))[0], cls, 2500 * len(train_vis))
        mdl = make_model().fit(F[tr], cls[tr])
        q = cached_quicklook(s, STEP)
        tarp = np.load(CACHE / f"tarp_{s.key}.npy")
        roi = ndi.binary_dilation(tarp, iterations=40)
        valid = np.isfinite(q).all(-1) & (q.sum(-1) != 0) & roi
        pred = np.full(valid.shape, 255, np.uint8)
        idx = np.nonzero(valid)
        Fq = features(q[idx], pairs)
        pred[idx] = mdl.predict(Fq).astype(np.uint8)
        np.save(CACHE / f"segmap_{s.key}.npy", pred)
        slots = np.load(CACHE / f"slots_{s.key}.npy")
        rows = []
        for m in res[s.key]["mounds"]:
            if not m["present"]:
                continue
            mm = slots == m["slot"]
            v = np.bincount(pred[mm][pred[mm] < N_CLS], minlength=N_CLS)
            sp = v[:N_SP]
            k = int(np.argmax(sp))
            rows.append({"block": m["block"], "position": m["position"], "truth": m["species_code"],
                         "pred": f"SP{k + 1}", "frac_species_px": float(sp.sum() / mm.sum()),
                         "purity": float(sp[k] / max(sp.sum(), 1))})
        acc = np.mean([r["truth"] == r["pred"] for r in rows])
        summary[s.key] = {"train_visits": [keys[u] for u in train_vis], "mound_acc": float(acc),
                          "mounds": rows}
        print(s.key, "trained on", [keys[u] for u in train_vis], "mound acc", round(acc, 3),
              "wrong:", [f'{r["block"]}{r["position"]} {r["truth"]}->{r["pred"]}' for r in rows if r["truth"] != r["pred"]])
    (CACHE / "segmap_summary.json").write_text(json.dumps(summary, indent=1))


if __name__ == "__main__":
    run()
