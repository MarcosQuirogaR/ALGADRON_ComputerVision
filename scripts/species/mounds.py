"""Locate the 20 algae mounds on the tarp and attach the species from the plan.

The mounds are the only large, compact, vegetated objects lying on the
low-NDVI plastic tarp, so they are found as NDVI connected components of the
expected size. Their centroids are then projected onto the tarp axis (first
principal direction of the centroid cloud) and sorted into 10 rows of two:
rows 1-2 are block P01 (south), rows 9-10 block P05 (north). Within a block the
far (north) row holds positions A/B and the near (south) row C/D; across-track,
A/C are on the west side and B/D on the east side, as in the plans.

Everything here runs on the 2 cm quicklook; mask geometry is then upsampled to
the native 1 cm grid when pixels are extracted (extract.py).
"""

from __future__ import annotations

import json
from dataclasses import dataclass, asdict

import numpy as np
from scipy import ndimage as ndi

from scenes import CACHE, SCENES, Scene, cached_quicklook, load_plan

STEP = 2  # quicklook decimation (2 cm pixels)


def band(wl: np.ndarray, nm: float) -> int:
    return int(np.argmin(np.abs(wl - nm)))


def ndvi(q: np.ndarray, wl: np.ndarray) -> np.ndarray:
    nir = q[..., band(wl, 800)]
    red = q[..., band(wl, 670)]
    with np.errstate(invalid="ignore", divide="ignore"):
        v = (nir - red) / (nir + red)
    v[~np.isfinite(v)] = np.nan
    return v


@dataclass
class Mound:
    block: str
    position: str
    species_code: str
    row: float     # centroid in native (1 cm) pixel rows
    col: float
    area_m2: float
    label_id: int  # component id in the quicklook label image


def _unit(X):
    return X / (np.linalg.norm(X, axis=-1, keepdims=True) + 1e-12)


def tarp_and_angle(q: np.ndarray, wl: np.ndarray):
    """Tarp mask (mounds included) and per-pixel spectral angle to the tarp.

    1. Soil is the bright-red majority of the swath; anything more than 15 deg
       (5x5 median) from the median soil spectrum is an artefact on the ground.
    2. The tarp is the union of large (>2 m2), dark (median R650 < 0.08) such
       objects; dark excludes the grey/white calibration panel. Striping gaps
       can split the tarp, hence the union and a closing before hole filling.
    3. The angle to the median spectrum of the tarp pixels themselves then
       separates mounds (and labels) from plastic.
    """
    valid = np.isfinite(q).all(-1) & (q.sum(-1) != 0)
    sl = slice(band(wl, 420), band(wl, 950))
    Xn = _unit(q[..., sl])
    r650 = np.where(valid, q[..., band(wl, 650)], np.nan)
    soil = valid & (r650 > np.nanpercentile(r650, 60))
    ref = _unit(np.median(Xn[soil], 0))
    a_soil = np.degrees(np.arccos(np.clip(Xn @ ref, -1, 1)))
    a_soil[~valid] = 0
    obj = ndi.binary_opening(ndi.median_filter(a_soil, 5) > 15, iterations=3)
    lab, n = ndi.label(obj)
    ids = np.arange(1, n + 1)
    size_m2 = ndi.sum(obj, lab, ids) * (0.01 * STEP) ** 2
    med650 = ndi.median(np.nan_to_num(r650), lab, ids)
    keep = ids[(size_m2 > 2.0) & (med650 < 0.08)]
    tarp = np.isin(lab, keep)
    tarp = ndi.binary_closing(tarp, structure=np.ones((3, 3)), iterations=8)
    tarp = ndi.binary_fill_holes(tarp) & valid
    tref = _unit(np.median(Xn[tarp], 0))
    ang = np.degrees(np.arccos(np.clip(Xn @ tref, -1, 1)))
    ang[~valid] = np.nan
    return tarp, ang, valid


def detect(scene: Scene, mound_deg: float = 20.0, min_m2: float = 0.08, max_m2: float = 0.75):
    cube = scene.open()
    q = cached_quicklook(scene, STEP)
    tarp, ang, valid = tarp_and_angle(q, cube.wavelengths)
    a = ndi.median_filter(np.nan_to_num(ang, nan=0), 3)
    m = tarp & (a > mound_deg)
    m = ndi.binary_opening(m, iterations=1)
    m = ndi.binary_closing(m, iterations=2)
    m = ndi.binary_fill_holes(m)
    return q, ang, m, cube, tarp


# Nominal geometry (m) along the tarp axis.
# V01: 0.6 m mounds, 0.8 m gap -> 1.4 m between the two row centres of a block.
# V02-V05: 0.5 m mounds -> 1.15 m (measured on the imagery). Between blocks the
# next row centre follows after ~1.7 m. Mounds were placed by hand, so the block
# pitch drifts (3.05-3.3 m in V01); rows are therefore tracked one by one,
# re-anchoring on every detected row, instead of fitting one global pitch.
ROW_PITCH = {"V01": 1.40}
DEFAULT_ROW_PITCH = 1.15
BLOCK_GAP = 1.70
FIRST_ROW_MAX_M = 1.2      # P01 south row centre lies within this distance of the tarp's south edge
ROW_TOL = 0.45
HALF_WIN = {"V01": 0.50}
DEFAULT_HALF_WIN = 0.42
MIN_MOUND_M2 = 0.05


def tarp_frame(tarp):
    """Origin (m), north and east unit vectors of the tarp, in (row, col) metres."""
    rr, cc = np.nonzero(tarp)
    T = np.c_[rr, cc].astype(float) * STEP * 0.01
    mu = T.mean(0)
    _, _, vt = np.linalg.svd(T[::7] - mu, full_matrices=False)
    ax = vt[0]
    if ax[0] > 0:
        ax = -ax
    east = np.array([ax[1], -ax[0]])
    if east[1] < 0:
        east = -east
    along_t = (T - mu) @ ax
    return mu, ax, east, float(np.percentile(along_t, 0.5)), float(np.percentile(along_t, 99.5))


def _compact(mask):
    rr, cc = np.nonzero(mask)
    pts = np.c_[rr, cc].astype(float)
    if len(pts) < 5:
        return False
    _, _, vt = np.linalg.svd(pts - pts.mean(0), full_matrices=False)
    proj = (pts - pts.mean(0)) @ vt.T
    fill = len(pts) / (np.ptp(proj[:, 0]) * np.ptp(proj[:, 1]) + 1)
    elong = np.ptp(proj[:, 0]) / (np.ptp(proj[:, 1]) + 1)
    return fill > 0.5 and elong < 2.5


def fit_slots(m, ang, tarp, visit: str, plan_rows):
    """Track the plan rows along the tarp and return one pixel mask per slot."""
    mu, ax, east, south, north = tarp_frame(tarp)
    lab, n = ndi.label(m)
    ids = np.arange(1, n + 1)
    area = ndi.sum(m, lab, ids) * (STEP * 0.01) ** 2
    com = np.array(ndi.center_of_mass(m, lab, ids)).reshape(-1, 2) * STEP * 0.01
    good = np.array([0.06 <= area[i] <= 0.6 and _compact(lab == k) for i, k in enumerate(ids)], bool)
    along = (com[good] - mu) @ ax - south
    across = (com[good] - mu) @ east
    # Two mound columns: 1-D two-means on the across coordinate.
    cw, ce = np.percentile(across, 25), np.percentile(across, 75)
    for _ in range(20):
        westc = np.abs(across - cw) < np.abs(across - ce)
        cw, ce = across[westc].mean(), across[~westc].mean()
    on_col = np.minimum(np.abs(across - cw), np.abs(across - ce)) < 0.3
    al = np.sort(along[on_col])
    d = ROW_PITCH.get(visit, DEFAULT_ROW_PITCH)
    # Row tracking from the south edge.
    first = al[al < FIRST_ROW_MAX_M]
    if not len(first):
        raise RuntimeError(f"{visit}: no mound row near the south edge")
    expected = float(np.median(first[np.abs(first - first.min()) < 0.2]))
    rows = []
    for b in range(5):
        for ns in ("south", "north"):
            near = al[np.abs(al - expected) < ROW_TOL]
            pos = float(np.median(near)) if len(near) else expected
            rows.append((pos, f"P0{b + 1}", ns, len(near) > 0))
            expected = pos + (d if ns == "south" else BLOCK_GAP)
    hw = HALF_WIN.get(visit, DEFAULT_HALF_WIN)
    plan = {(r["block"], r["position"]): r["species_code"] for r in plan_rows if r["visit"] == visit}
    R, Cc = np.mgrid[0:m.shape[0], 0:m.shape[1]].astype(np.float32) * (STEP * 0.01)
    PA = (R - mu[0]) * ax[0] + (Cc - mu[1]) * ax[1] - south
    PX = (R - mu[0]) * east[0] + (Cc - mu[1]) * east[1]
    slots = np.zeros(m.shape, np.int16)
    out, sid = [], 0
    for ca, block, ns, row_seen in rows:
        for west in (True, False):
            sid += 1
            pos = ("A" if west else "B") if ns == "north" else ("C" if west else "D")
            cx = cw if west else ce
            box = (np.abs(PA - ca) < hw) & (np.abs(PX - cx) < hw)
            win, how = None, "none"
            # Strict mask only: a looser per-slot threshold was tested and produced
            # false detections on tarp folds (V01alt north end), so it is not used.
            for cand_mask, lo, hi, need_compact, tag in ((m, MIN_MOUND_M2, 0.6, False, "strict"),):
                w_ = box & cand_mask
                lw, nw = ndi.label(w_)
                if not nw:
                    continue
                sz = ndi.sum(w_, lw, np.arange(1, nw + 1))
                w_ = ndi.binary_fill_holes(lw == (1 + int(np.argmax(sz))))
                a_ = float(w_.sum() * (STEP * 0.01) ** 2)
                if lo <= a_ <= hi and (not need_compact or _compact(w_)):
                    win, how = w_, tag
                    break
            present = win is not None
            a_m2 = float(win.sum() * (STEP * 0.01) ** 2) if present else 0.0
            ctr = (float("nan"), float("nan"))
            if present:
                slots[win] = sid
                rr, cc = np.nonzero(win)
                ctr = (float(rr.mean() * STEP), float(cc.mean() * STEP))
            out.append({"slot": sid, "block": block, "position": pos,
                        "species_code": plan[(block, pos)], "present": bool(present),
                        "area_m2": round(a_m2, 3), "row": ctr[0], "col": ctr[1],
                        "row_along_m": round(ca, 3), "row_detected": row_seen, "mask": how})
    fit = {"row_pitch_m": d, "column_spacing_m": round(float(ce - cw), 3), "col_west_m": float(cw), "col_east_m": float(ce),
           "tarp_length_m": round(north - south, 2),
           "axis_deg_from_north": round(float(np.degrees(np.arctan2(ax[1], -ax[0]))), 2),
           "rows_along_m": [round(r[0], 2) for r in rows],
           "n_present": int(sum(s["present"] for s in out)),
           "frame": {"origin_m": [float(mu[0]), float(mu[1])], "north": [float(ax[0]), float(ax[1])],
                     "east": [float(east[0]), float(east[1])], "south_edge_m": south}}
    return slots, out, fit


def run():
    plan = load_plan()
    result = {}
    for s in SCENES:
        q, ang, m, cube, tarp = detect(s)
        slots, mounds, fit = fit_slots(m, ang, tarp, s.visit, plan)
        np.save(CACHE / f"slots_{s.key}.npy", slots)
        np.save(CACHE / f"tarp_{s.key}.npy", tarp)
        result[s.key] = {"fit": fit, "mounds": mounds}
        absent = [f"{x['block']}{x['position']}" for x in mounds if not x["present"]]
        areas = [x["area_m2"] for x in mounds if x["present"]]
        print(s.key, {k: fit[k] for k in ("column_spacing_m", "tarp_length_m", "axis_deg_from_north", "n_present", "rows_along_m")},
              "absent", absent, "area", np.round([min(areas), np.median(areas), max(areas)], 2))
    (CACHE / "mounds.json").write_text(json.dumps(result, indent=1))
    return result


if __name__ == "__main__":
    run()
