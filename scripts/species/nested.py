"""Leave-one-visit-out with the label audit nested inside each fold.

In classify.py "clean", the mounds removed from training were flagged with
models that had seen the labels of the test visit. Here, for every held-out
visit v, the audit is repeated using only the four training visits (inner
leave-one-visit-out with SVM, RF and LDA on plan labels, same rule as
audit.py), the flagged training mounds are removed, and the five models are
trained on the rest and tested on v. The test visit never influences which
training mounds are kept. All models see the same training pixels in a fold.

Uncertainty: per-visit spread (mean and SD over the five folds), a cluster
bootstrap over mounds (2000 resamples, mounds resampled within each visit) for
pooled OA and macro F1, and Wilson intervals for mound accuracy.

Writes classify_results_nested.json.
"""

from __future__ import annotations

import json
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from sklearn.metrics import f1_score

from audit import VOTE_MIN
from classify import (N_SP, TRAIN_PER_CLASS_VISIT, feature_bands, features, flagged_mask, metrics,
                      models)
from scenes import CACHE

AUDIT_MODELS = ("SVM", "RF", "LDA")


def _subsample(idx, y, per_class, seed):
    rng = np.random.default_rng(seed)
    return np.concatenate([rng.choice(idx[y[idx] == k], size=min(per_class, int((y[idx] == k).sum())),
                                      replace=False) for k in np.unique(y[idx])])


def _mound_votes(y, p, sk):
    out = {}
    for key in np.unique(sk):
        m = sk == key
        vote = np.bincount(p[m], minlength=N_SP)
        out[int(key)] = (int(y[m][0]), int(np.argmax(vote)), float(vote.max() / m.sum()))
    return out


def fold(v):
    d = np.load(CACHE / "pixels.npz")
    X, cls, slot, scene, keys = d["X"], d["cls"], d["slot"], d["scene"], list(d["scene_keys"])
    F = features(X, feature_bands(d["wl"]))
    sp = cls < N_SP
    principal = [keys.index(k) for k in ("V01", "V02", "V03", "V04", "V05")]
    sk = scene.astype(np.int32) * 100 + slot
    train_vis = [u for u in principal if u != v]
    mk = models()
    # inner audit on the four training visits only
    inner_flags = []
    for u in train_vis:
        tr = _subsample(np.nonzero(sp & np.isin(scene, [w for w in train_vis if w != u]))[0], cls,
                        TRAIN_PER_CLASS_VISIT * 3, seed=1000 * v + u)
        te = np.nonzero(sp & (scene == u))[0]
        votes = {}
        for name in AUDIT_MODELS:
            p = mk[name]().fit(F[tr], cls[tr]).predict(F[te]).astype(int)
            votes[name] = _mound_votes(cls[te], p, sk[te])
        for key, (t, p, f) in votes["SVM"].items():
            if p != t and f >= VOTE_MIN and all(votes[n][key][1] != t for n in ("RF", "LDA")):
                inner_flags.append(key)
    excl = np.isin(sk, inner_flags)
    tr = _subsample(np.nonzero(sp & ~excl & np.isin(scene, train_vis))[0], cls,
                    TRAIN_PER_CLASS_VISIT * 4, seed=v)
    te = np.nonzero(sp & (scene == v))[0]
    preds = {}
    for name, make in mk.items():
        preds[name] = make().fit(F[tr], cls[tr]).predict(F[te]).astype(int)
    return v, keys[v], [int(k) for k in inner_flags], te, preds


def wilson(k, n, z=1.96):
    p = k / n
    c = (p + z * z / (2 * n)) / (1 + z * z / n)
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / (1 + z * z / n)
    return [float(c - h), float(c + h)]


def cluster_bootstrap(y, p, sk, scene, n_boot=2000, seed=0):
    rng = np.random.default_rng(seed)
    mounds = np.unique(sk)
    idx_of = {k: np.nonzero(sk == k)[0] for k in mounds}
    vis_of = {k: int(k // 100) for k in mounds}
    by_vis = {}
    for k in mounds:
        by_vis.setdefault(vis_of[k], []).append(k)
    oas, f1s = [], []
    for _ in range(n_boot):
        pick = np.concatenate([idx_of[k] for vv, ks in by_vis.items() for k in rng.choice(ks, len(ks))])
        oas.append((y[pick] == p[pick]).mean())
        f1s.append(f1_score(y[pick], p[pick], average="macro", labels=range(N_SP)))
    return ([float(x) for x in np.percentile(oas, [2.5, 97.5])],
            [float(x) for x in np.percentile(f1s, [2.5, 97.5])])


def run():
    t0 = time.time()
    d = np.load(CACHE / "pixels.npz")
    cls, slot, scene, keys = d["cls"], d["slot"], d["scene"], list(d["scene_keys"])
    sk = scene.astype(np.int32) * 100 + slot
    principal = [keys.index(k) for k in ("V01", "V02", "V03", "V04", "V05")]
    flag_orig = flagged_mask(slot, scene, keys)          # test-side stratification only
    with ProcessPoolExecutor(5) as ex:
        folds = list(ex.map(fold, principal))
    print(f"folds done in {time.time() - t0:.0f}s")
    out = {"protocol": "LOVO with the label audit nested in each fold", "inner_flags": {}, "models": {}}
    for v, key, flags, te, _ in folds:
        out["inner_flags"][key] = [{"visit": keys[k // 100], "slot": k % 100} for k in flags]
    for name in models():
        ys, ps, ks, fl, per = [], [], [], [], {}
        for v, key, flags, te, preds in folds:
            ys.append(cls[te]); ps.append(preds[name]); ks.append(sk[te]); fl.append(flag_orig[te])
            per[key] = metrics(cls[te], preds[name], sk[te])
        y, p, k, f = map(np.concatenate, (ys, ps, ks, fl))
        pooled, pooled_ok = metrics(y, p, k), metrics(y[~f], p[~f], k[~f])
        oa_ci, f1_ci = cluster_bootstrap(y, p, k, scene)
        oa_ci_ok, f1_ci_ok = cluster_bootstrap(y[~f], p[~f], k[~f], scene)
        pv = np.array([per[kk]["oa"] for kk in per])
        nm = pooled["n_mounds"]; nok = round(pooled["mound_acc"] * nm)
        nm2 = pooled_ok["n_mounds"]; nok2 = round(pooled_ok["mound_acc"] * nm2)
        out["models"][name] = {
            "per_visit_oa": {kk: per[kk]["oa"] for kk in per},
            "per_visit_mounds": {kk: [round(per[kk]["mound_acc"] * per[kk]["n_mounds"]), per[kk]["n_mounds"]] for kk in per},
            "fold_oa_mean": float(pv.mean()), "fold_oa_sd": float(pv.std(ddof=1)),
            "pooled": {kk: pooled[kk] for kk in ("oa", "macro_f1", "kappa", "f1", "cm", "mound_acc", "n_mounds", "mounds")},
            "pooled_ci": {"oa": oa_ci, "macro_f1": f1_ci, "mound_acc_wilson": wilson(nok, nm)},
            "pooled_unflagged": {kk: pooled_ok[kk] for kk in ("oa", "macro_f1", "kappa", "f1", "cm", "mound_acc", "n_mounds", "mounds")},
            "pooled_unflagged_ci": {"oa": oa_ci_ok, "macro_f1": f1_ci_ok, "mound_acc_wilson": wilson(nok2, nm2)},
        }
        print(f"{name:4s} OA {pooled['oa']:.3f} [{oa_ci[0]:.3f},{oa_ci[1]:.3f}] mF1 {pooled['macro_f1']:.3f} "
              f"k {pooled['kappa']:.3f} mounds {nok}/{nm} | per-visit {pv.round(3)} mean {pv.mean():.3f}±{pv.std(ddof=1):.3f} "
              f"| unflagged OA {pooled_ok['oa']:.3f} mounds {nok2}/{nm2}")
    (CACHE / "classify_results_nested.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out["inner_flags"]))
    print(f"total {time.time() - t0:.0f}s")


if __name__ == "__main__":
    run()
