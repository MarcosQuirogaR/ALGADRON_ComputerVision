"""Species recognition on the Praia da Ladeira beach mosaics (April 2026).

The classifier is trained on the five principal controlled-plot scenes and
applied, pixel by pixel, to the vegetated part of each beach mosaic
(NDVI >= 0.25, the same model-free threshold used in the unsupervised part).
There is no labelled reference on the beach, so two safeguards are applied:

1. Open-set rejection. Each species is modelled as a Gaussian in a PCA space of
   the training features. A pixel whose squared Mahalanobis distance to its
   predicted class exceeds the 99th percentile observed for correctly
   classified pixels of held-out visits (LOVO) is labelled "unknown" instead of
   being forced into one of the four species.
2. Literature-reference group match (diagnostic only). Every vegetated pixel
   is matched (spectral angle, 450-700 nm) to the literature green- and
   brown-algae references of the unsupervised chain. In practice 98-100% of
   beach vegetation falls nearer the green reference whatever its pigments, so
   this match is NOT a usable check; it is kept to document that limitation.
   The label-free checks used in the paper are in beach_check.py and
   beach_purity.py (plot-derived GPI, BAI and NIR-slope ranges).
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

from classify import N_SP, features, feature_bands, flagged_mask, subsample
from scenes import BEACH_ROOT, CACHE, SPECIES_CODES

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from algadron_hsi.io import open_cube  # noqa: E402
from algadron_hsi.labeling import load_references  # noqa: E402

FLIGHTS = {
    "BlockA": BEACH_ROOT / "flight-1" / "Zona_Captura_4-21_mosaic.bip.hdr",
    "BlockB": BEACH_ROOT / "flight-2" / "Zona_Captura_27-44_mosaic.bip.hdr",
}
NDVI_THR = 0.25
N_PC = 20
UNKNOWN = N_SP + 1     # map code: 0 no-veg/no-data, 1..4 species, 5 unknown


class OpenSetModel:
    def __init__(self, clf):
        self.clf = clf

    def fit(self, F, y):
        from sklearn.decomposition import PCA
        from sklearn.preprocessing import StandardScaler
        self.clf.fit(F, y)
        self.sc = StandardScaler().fit(F)
        Z = self.sc.transform(F)
        self.pca = PCA(N_PC, random_state=0).fit(Z)
        P = self.pca.transform(Z)
        self.mu, self.icov = [], []
        for k in range(N_SP):
            Pk = P[y == k]
            self.mu.append(Pk.mean(0))
            cov = np.cov(Pk.T) + 1e-6 * np.eye(N_PC)
            self.icov.append(np.linalg.inv(cov))
        return self

    def d2(self, F, pred):
        P = self.pca.transform(self.sc.transform(F))
        out = np.empty(len(F))
        for k in range(N_SP):
            m = pred == k
            if m.any():
                D = P[m] - self.mu[k]
                out[m] = np.einsum("ij,jk,ik->i", D, self.icov[k], D)
        return out

    def predict(self, F):
        p = self.clf.predict(F).astype(int)
        return p, self.d2(F, p)


def make_classifier():
    from sklearn.pipeline import make_pipeline
    from sklearn.preprocessing import StandardScaler
    from sklearn.svm import SVC
    return make_pipeline(StandardScaler(), SVC(C=10, gamma="scale", random_state=0))


def calibrate_threshold(F, cls, scene, principal):
    """99th percentile of d2 for correct predictions on held-out visits."""
    vals = []
    for v in principal:
        tr = subsample(np.nonzero((cls < N_SP) & np.isin(scene, [u for u in principal if u != v]))[0],
                       cls, 6000)
        te = np.nonzero((cls < N_SP) & (scene == v))[0]
        te = np.random.default_rng(v).choice(te, size=min(8000, len(te)), replace=False)
        m = OpenSetModel(make_classifier()).fit(F[tr], cls[tr])
        p, d2 = m.predict(F[te])
        vals.append(d2[p == cls[te]])
    return float(np.percentile(np.concatenate(vals), 99))


def group_refs(wl):
    names, spectra = load_references(wl)
    return {k: spectra[names.index(k)] for k in ("green algae", "brown algae")}


def run():
    d = np.load(CACHE / "pixels.npz")
    X, cls, scene, keys, wl = d["X"], d["cls"], d["scene"], list(d["scene_keys"]), d["wl"]
    flag = flagged_mask(d["slot"], scene, keys)   # probable mounting deviations: never used for training
    pairs = feature_bands(wl)
    F = features(X, pairs)
    principal = [keys.index(k) for k in ("V01", "V02", "V03", "V04", "V05")]
    thr = calibrate_threshold(F, np.where(flag, 99, cls), scene, principal)
    tr = subsample(np.nonzero((cls < N_SP) & ~flag & np.isin(scene, principal))[0], cls, 12000)
    model = OpenSetModel(make_classifier()).fit(F[tr], cls[tr])
    lab_means = np.stack([F[(cls == k) & ~flag & np.isin(scene, principal)].mean(0) for k in range(N_SP)])
    out = {"d2_threshold": thr, "ndvi_threshold": NDVI_THR, "flights": {}}
    for name, hdr in FLIGHTS.items():
        cube = open_cube(hdr)
        assert np.allclose(cube.wavelengths, wl, atol=0.05), "band centres differ"
        refs = group_refs(cube.wavelengths)
        vis = (cube.wavelengths >= 450) & (cube.wavelengths <= 700)
        R = np.stack([refs["green algae"][vis], refs["brown algae"][vis]])
        R /= np.linalg.norm(R, axis=1, keepdims=True)
        i670, i800 = int(np.argmin(abs(wl - 670))), int(np.argmin(abs(wl - 800)))
        cmap = np.zeros((cube.n_rows, cube.n_cols), np.uint8)
        d2map = np.full((cube.n_rows, cube.n_cols), np.nan, np.float32)
        grp = np.zeros((cube.n_rows, cube.n_cols), np.uint8)   # 1 green, 2 brown (literature refs)
        n_valid = 0
        sums = np.zeros((N_SP + 2, F.shape[1]))
        cnts = np.zeros(N_SP + 2)
        for rsl, block in cube.iter_blocks():
            nr = rsl.stop - rsl.start
            valid = cube.valid_mask(block)
            n_valid += int(valid.sum())
            nir, red = block[:, i800], block[:, i670]
            with np.errstate(invalid="ignore", divide="ignore"):
                nd = (nir - red) / (nir + red)
            veg = valid & (nd >= NDVI_THR)
            if not veg.any():
                continue
            Fv = features(block[veg], pairs)
            p, dd = model.predict(Fv)
            code = np.where(dd > thr, UNKNOWN, p + 1).astype(np.uint8)
            flat = np.zeros(len(block), np.uint8); flat[veg] = code
            cmap[rsl] = flat.reshape(nr, -1)
            flat_d = np.full(len(block), np.nan, np.float32); flat_d[veg] = dd
            d2map[rsl] = flat_d.reshape(nr, -1)
            V = block[veg][:, vis]
            ang = np.arccos(np.clip((V / np.linalg.norm(V, axis=1, keepdims=True)) @ R.T, -1, 1))
            g = np.zeros(len(block), np.uint8); g[veg] = 1 + np.argmin(ang, 1)
            grp[rsl] = g.reshape(nr, -1)
            for c in range(1, N_SP + 2):
                mm = code == c
                if mm.any():
                    sums[c] += Fv[mm].sum(0); cnts[c] += mm.sum()
        np.save(CACHE / f"beach_{name}_classes.npy", cmap)
        np.save(CACHE / f"beach_{name}_d2.npy", d2map)
        np.save(CACHE / f"beach_{name}_group.npy", grp)
        n_veg = int((cmap > 0).sum())
        px_m2 = cube.pixel_area
        cover = {("unknown" if c == UNKNOWN else SPECIES_CODES[c - 1]):
                 {"pixels": int((cmap == c).sum()),
                  "pct_of_vegetated": 100 * float((cmap == c).sum()) / max(n_veg, 1),
                  "area_m2": float((cmap == c).sum() * px_m2)} for c in range(1, N_SP + 2)}
        # group agreement on accepted pixels
        acc = (cmap >= 1) & (cmap <= N_SP)
        sp_group = np.where(np.isin(cmap, [1, 3]), 1, np.where(np.isin(cmap, [2, 4]), 2, 0))
        agree = float((sp_group[acc] == grp[acc]).mean()) if acc.any() else float("nan")
        beach_means = (sums[1:N_SP + 1] / np.maximum(cnts[1:N_SP + 1, None], 1))
        out["flights"][name] = {
            "valid_pixels": n_valid, "vegetated_pixels": n_veg,
            "vegetated_pct_of_valid": 100 * n_veg / n_valid,
            "pixel_area_m2": px_m2, "cover": cover,
            "group_agreement_accepted": agree,
            "group_ref_green_pct_of_vegetated": 100 * float((grp == 1).sum()) / max(n_veg, 1),
            "beach_vs_lab_shape_angle_deg": [
                float(np.degrees(np.arccos(np.clip(
                    beach_means[k] @ lab_means[k] / (np.linalg.norm(beach_means[k]) * np.linalg.norm(lab_means[k]) + 1e-12),
                    -1, 1)))) if cnts[k + 1] else None for k in range(N_SP)],
        }
        np.save(CACHE / f"beach_{name}_species_means.npy", beach_means)
        print(name, json.dumps(out["flights"][name], indent=None)[:900])
    np.save(CACHE / "lab_species_means.npy", lab_means)
    (CACHE / "beach_results.json").write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    run()
