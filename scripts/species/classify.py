"""Species classification of mound pixels and its validation.

Protocols
---------
LOVO  leave-one-visit-out over the five principal scenes: train on four visits,
      test on the fifth. Pixels of one mound never appear in both sets, and the
      test visit was mounted, flown and calibrated on a different day.
ALT   train on the principal scenes and test on the alternative pass of V01
      (same mounds, second flight line, separate panel calibration). Reported
      both with V01 in training (repeatability of the same mounds) and without
      it (fully independent mounds).

Features: reflectance 400-900 nm, O2-A band (755-772 nm) removed, binned to
~4 nm, each spectrum divided by its own mean ("shape" features). The brightness
normalisation removes most of the illumination and canopy-thickness effects
that differ between days.
"""

from __future__ import annotations

import json
import time

import numpy as np
from sklearn.discriminant_analysis import LinearDiscriminantAnalysis
from sklearn.decomposition import PCA
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import cohen_kappa_score, confusion_matrix, f1_score
from sklearn.neural_network import MLPClassifier
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.svm import SVC

from scenes import CACHE, SPECIES_CODES

N_SP = 4
TRAIN_PER_CLASS_VISIT = 2500
RNG = np.random.default_rng(42)


def feature_bands(wl):
    keep = (wl >= 400) & (wl <= 900) & ~((wl > 755) & (wl < 772))
    idx = np.nonzero(keep)[0]
    # bin pairs of adjacent kept bands (~4 nm)
    pairs = [idx[i:i + 2] for i in range(0, len(idx) - 1, 2)]
    return pairs


def features(X, pairs, normalise=True):
    F = np.stack([X[:, p].mean(1) for p in pairs], 1)
    if normalise:
        F = F / F.mean(1, keepdims=True)
    return F.astype(np.float32)


class SAM:
    """Spectral angle to the class mean spectrum (no training beyond the means)."""

    def fit(self, F, y):
        self.classes_ = np.unique(y)
        M = np.stack([F[y == k].mean(0) for k in self.classes_])
        self.M = M / np.linalg.norm(M, axis=1, keepdims=True)
        return self

    def decision(self, F):
        Fn = F / np.linalg.norm(F, axis=1, keepdims=True)
        return Fn @ self.M.T

    def predict(self, F):
        return self.classes_[np.argmax(self.decision(F), 1)]

    def predict_proba(self, F):
        s = self.decision(F) * 50
        e = np.exp(s - s.max(1, keepdims=True))
        return e / e.sum(1, keepdims=True)


def models():
    return {
        "SAM": lambda: SAM(),
        "LDA": lambda: make_pipeline(StandardScaler(), PCA(40, random_state=0),
                                     LinearDiscriminantAnalysis()),
        "RF": lambda: RandomForestClassifier(300, min_samples_leaf=3, n_jobs=-1, random_state=0),
        "SVM": lambda: make_pipeline(StandardScaler(), SVC(C=10, gamma="scale", probability=False,
                                                           random_state=0)),
        "MLP": lambda: make_pipeline(StandardScaler(), MLPClassifier((128, 64), alpha=1e-3,
                                                                     max_iter=300, early_stopping=True,
                                                                     random_state=0)),
    }


def subsample(mask_idx, y, per_class):
    out = []
    for k in np.unique(y[mask_idx]):
        ii = mask_idx[y[mask_idx] == k]
        out.append(RNG.choice(ii, size=min(per_class, len(ii)), replace=False))
    return np.concatenate(out)


def metrics(y, p, slot_key):
    out = {"oa": float((y == p).mean()),
           "macro_f1": float(f1_score(y, p, average="macro", labels=range(N_SP))),
           "kappa": float(cohen_kappa_score(y, p)),
           "f1": f1_score(y, p, average=None, labels=range(N_SP)).round(4).tolist(),
           "cm": confusion_matrix(y, p, labels=range(N_SP)).tolist()}
    # mound level: majority vote over the core pixels of each mound
    ok, n = 0, 0
    mound_rows = []
    for key in np.unique(slot_key):
        m = slot_key == key
        vote = np.bincount(p[m], minlength=N_SP)
        pred = int(np.argmax(vote))
        truth = int(y[m][0])
        ok += pred == truth
        n += 1
        mound_rows.append((int(key), truth, pred, float(vote[pred] / m.sum())))
    out["mound_acc"] = ok / n
    out["n_mounds"] = n
    out["mounds"] = mound_rows
    return out


def flagged_mask(slot, scene, keys):
    """True for pixels of mounds flagged as probable mounting deviations (audit.py)."""
    p = CACHE / "flagged.json"
    out = np.zeros(len(slot), bool)
    if not p.exists():
        return out
    for f in json.loads(p.read_text()):
        out |= (scene == keys.index(f["visit"])) & (slot == f["slot"])
    return out


def run(tag: str = "clean"):
    d = np.load(CACHE / "pixels.npz")
    X, cls, slot, scene, keys = d["X"], d["cls"], d["slot"], d["scene"], list(d["scene_keys"])
    flag = flagged_mask(slot, scene, keys) if tag == "clean" else np.zeros(len(slot), bool)
    wl = d["wl"]
    pairs = feature_bands(wl)
    F = features(X, pairs)
    sp = cls < N_SP
    principal = [keys.index(k) for k in ("V01", "V02", "V03", "V04", "V05")]
    alt = keys.index("V01alt")
    slot_key = scene.astype(np.int32) * 100 + slot
    results = {"features": {"n": F.shape[1], "range_nm": [float(wl[pairs[0][0]]), float(wl[pairs[-1][-1]])]},
               "lovo": {}, "alt": {}}
    for name, make in models().items():
        t0 = time.time()
        res_v = {}
        all_y, all_p, all_f, all_k = [], [], [], []
        for v in principal:
            tr = subsample(np.nonzero(sp & ~flag & np.isin(scene, [u for u in principal if u != v]))[0],
                           cls, TRAIN_PER_CLASS_VISIT * 4)
            te = np.nonzero(sp & (scene == v))[0]
            mdl = make().fit(F[tr], cls[tr])
            p = mdl.predict(F[te]).astype(int)
            res_v[keys[v]] = metrics(cls[te], p, slot_key[te])
            all_y.append(cls[te]); all_p.append(p); all_f.append(flag[te]); all_k.append(slot_key[te])
        y, p, fl, sk = map(np.concatenate, (all_y, all_p, all_f, all_k))
        pooled = metrics(y, p, sk)
        pooled_ok = metrics(y[~fl], p[~fl], sk[~fl])
        results["lovo"][name] = {"per_visit": res_v, "pooled": pooled, "pooled_unflagged": pooled_ok}
        # Alternative pass
        res_a = {}
        for alt_tag, train_vis in (("with_V01", principal), ("without_V01", principal[1:])):
            tr = subsample(np.nonzero(sp & ~flag & np.isin(scene, train_vis))[0], cls, TRAIN_PER_CLASS_VISIT * len(train_vis))
            te = np.nonzero(sp & (scene == alt))[0]
            mdl = make().fit(F[tr], cls[tr])
            p = mdl.predict(F[te]).astype(int)
            res_a[alt_tag] = metrics(cls[te], p, slot_key[te])
        results["alt"][name] = res_a
        print(f"{name:4s} LOVO OA={pooled['oa']:.3f} mF1={pooled['macro_f1']:.3f} "
              f"mound={pooled['mound_acc']:.3f} | unflagged OA={pooled_ok['oa']:.3f} mF1={pooled_ok['macro_f1']:.3f} "
              f"mound={pooled_ok['mound_acc']:.3f} | per-visit OA "
              + " ".join(f"{k}:{r['oa']:.2f}" for k, r in res_v.items())
              + f" | ALT OA with/without V01 {res_a['with_V01']['oa']:.3f}/{res_a['without_V01']['oa']:.3f}"
              f" mound {res_a['with_V01']['mound_acc']:.2f}/{res_a['without_V01']['mound_acc']:.2f}"
              f" ({time.time() - t0:.0f}s)")
    results["n_flagged_mounds"] = int(len(np.unique(slot_key[flag])))
    (CACHE / f"classify_results_{tag}.json").write_text(json.dumps(results, indent=1))
    return results


if __name__ == "__main__":
    import sys
    run(sys.argv[1] if len(sys.argv) > 1 else "clean")
