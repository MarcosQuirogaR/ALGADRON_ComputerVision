"""Publication figures and tables for the controlled-plot and beach species work.

Usage:  python figures.py [name ...]   (default: all figures whose inputs exist)
Output: ../../mdpi-report/figures/sp_*.png and sp_*.csv
"""

from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import ListedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle
from PIL import Image
from scipy import ndimage as ndi

from classify import N_SP, feature_bands, features, flagged_mask
from mounds import STEP, band
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from algadron_hsi.viz import map_marks
from scenes import (CACHE, CLASS_COLOURS, PRINCIPAL, SCENES, SPECIES, SPECIES_CODES,
                    SPECIES_COLOURS, cached_quicklook)

OUT = Path(__file__).resolve().parents[2] / "mdpi-report" / "figures"
OUT.mkdir(parents=True, exist_ok=True)
INK = "#333333"
MODEL_ORDER = ["SAM", "LDA", "RF", "MLP", "SVM"]


def style():
    matplotlib.rcParams.update({
        "figure.dpi": 150, "savefig.dpi": 300, "font.family": "serif", "font.size": 8,
        "axes.titlesize": 8.5, "axes.labelsize": 8, "axes.edgecolor": "#888888",
        "axes.linewidth": 0.6, "xtick.color": "#555555", "ytick.color": "#555555",
        "xtick.major.width": 0.5, "ytick.major.width": 0.5, "legend.frameon": False,
        "axes.grid": False, "text.color": INK, "axes.labelcolor": INK,
    })


def sp_label(code, short=True):
    name = SPECIES[code]
    return f"{code} {name}" if not short else name


def species_legend(ax_or_fig, extra=(), loc="lower center", ncol=4, **kw):
    handles = [Patch(fc=SPECIES_COLOURS[c], ec="none", label=SPECIES[c]) for c in SPECIES_CODES]
    handles += list(extra)
    return ax_or_fig.legend(handles=handles, loc=loc, ncol=ncol, fontsize=7.5,
                            prop={"style": "italic", "size": 7.5}, **kw)


def rgb_of(q, wl, gain=None):
    rgb = q[..., [band(wl, 640), band(wl, 550), band(wl, 460)]]
    valid = np.isfinite(rgb).all(-1) & (rgb.sum(-1) > 0)
    if gain is None:
        gain = 0.95 / np.nanpercentile(rgb[valid], 99.5)
    out = np.clip(np.nan_to_num(rgb) * gain, 0, 1) ** 0.8
    out[~valid] = 1.0
    return out


_ROT = {}


def _axis_tilt(mask):
    rr, cc = np.nonzero(mask)
    C = np.cov(np.c_[rr - rr.mean(), cc - cc.mean()].T)
    w, V = np.linalg.eigh(C)
    v = V[:, -1]
    if v[0] < 0:
        v = -v
    return np.degrees(np.arctan2(v[1], v[0]))   # 0 = vertical


def rotate_to_tarp(img, fit, order=0, cval=0, key=None):
    """Rotate an image so that the long tarp axis is vertical (north stays up)."""
    return ndi.rotate(img, _ROT[key], reshape=True, order=order, cval=cval)


def set_rotation(key, tarp):
    t = _axis_tilt(tarp)
    best = None
    for a in (t, -t):
        r = ndi.rotate(tarp.astype(np.uint8), a, reshape=True, order=0) > 0
        e = abs(_axis_tilt(r))
        if best is None or e < best[0]:
            best = (e, a)
    _ROT[key] = best[1]


def _crop_box(mask, pad=12):
    rr = np.nonzero(mask.any(1))[0]
    cc = np.nonzero(mask.any(0))[0]
    return slice(max(rr.min() - pad, 0), rr.max() + pad), slice(max(cc.min() - pad, 0), cc.max() + pad)


# ---------------------------------------------------------------- layout figure
def fig_plots():
    res = json.loads((CACHE / "mounds.json").read_text())
    flagged = {(f["visit"], f["slot"]) for f in json.loads((CACHE / "flagged.json").read_text())}
    fig, axs = plt.subplots(1, len(SCENES), figsize=(7.2, 4.6))
    for ax, s in zip(axs, SCENES):
        cube = s.open()
        q = cached_quicklook(s, STEP)
        fit = res[s.key]["fit"]
        tarp = np.load(CACHE / f"tarp_{s.key}.npy")
        set_rotation(s.key, tarp)
        slots = np.load(CACHE / f"slots_{s.key}.npy")
        rgb = rotate_to_tarp(rgb_of(q, cube.wavelengths), fit, order=1, cval=1.0, key=s.key)
        t_r = rotate_to_tarp(tarp.astype(np.uint8), fit, key=s.key) > 0
        s_r = rotate_to_tarp(slots, fit, key=s.key)
        rs, cs = _crop_box(t_r, pad=14)
        ax.imshow(rgb[rs, cs], interpolation="bilinear")
        for m in res[s.key]["mounds"]:
            if not m["present"]:
                continue
            mm = (s_r[rs, cs] == m["slot"])
            col = SPECIES_COLOURS[m["species_code"]]
            ls = "--" if (s.visit, m["slot"]) in flagged else "-"
            ax.contour(mm, [0.5], colors=[col], linewidths=1.3 if ls == "-" else 1.6, linestyles=ls)
        ax.set_title(f"{s.key.replace('V01alt', 'V01 alt.')}\n{s.date[5:].replace('-', '/')}", fontsize=7.5)
        map_marks(ax, 0.01 * STEP, 1, north_deg=_ROT[s.key], scale=(s is SCENES[0]))
        ax.set_xticks([]); ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_visible(False)
        if s.key in ("V01", "V02"):
            # block labels from the rotated slot centroids (P01 south ... P05 north)
            for b in range(1, 6):
                ids = [m["slot"] for m in res[s.key]["mounds"] if m["present"] and m["block"] == f"P0{b}"]
                if not ids:
                    continue
                rr = np.nonzero(np.isin(s_r[rs, cs], ids))[0]
                ax.text(-3, rr.mean(), f"P0{b}", ha="right", va="center", fontsize=6.5, color=INK)
    extra = [Line2D([], [], color=INK, lw=1.1, ls="--", label="image contradicts plan")]
    species_legend(fig, extra=extra, loc="lower center", ncol=5, bbox_to_anchor=(0.5, -0.01))
    fig.subplots_adjust(left=0.04, right=0.995, top=0.92, bottom=0.07, wspace=0.05)
    fig.savefig(OUT / "sp_fig_plots.png", bbox_inches="tight")
    plt.close(fig)


# ---------------------------------------------------------------- spectra figure
def fig_spectra():
    d = np.load(CACHE / "pixels.npz")
    X, cls, scene, keys, wl, slot = d["X"], d["cls"], d["scene"], list(d["scene_keys"]), d["wl"], d["slot"]
    flag = flagged_mask(slot, scene, keys)
    pr = np.isin(scene, [keys.index(s.key) for s in PRINCIPAL]) & ~flag
    keep = (wl >= 400) & (wl <= 900) & ~((wl > 755) & (wl < 772))
    fig, axs = plt.subplots(1, 3, figsize=(7.2, 2.5), gridspec_kw={"width_ratios": [1, 1, 1]})
    w = wl[keep]
    for k, code in enumerate(SPECIES_CODES):
        m = pr & (cls == k)
        R = X[m][:, keep]
        med = np.median(R, 0)
        q1, q3 = np.percentile(R, [25, 75], 0)
        col = SPECIES_COLOURS[code]
        axs[0].fill_between(w, q1, q3, color=col, alpha=0.18, lw=0)
        axs[0].plot(w, med, color=col, lw=1.4, label=SPECIES[code])
        N = R / R.mean(1, keepdims=True)
        axs[1].plot(w, np.median(N, 0), color=col, lw=1.4)
        # per-visit spread of the shape (thin lines)
        for v in [keys.index(s.key) for s in PRINCIPAL]:
            mv = (scene[pr] == v) & (cls[pr] == k)
            if mv.sum() < 100:
                continue
            Rv = X[pr][mv][:, keep]
            Nv = Rv / Rv.mean(1, keepdims=True)
            axs[2].plot(w, np.median(Nv, 0), color=col, lw=0.7, alpha=0.9)
    for code in ("tarp",):
        m = np.isin(scene, [keys.index(s.key) for s in PRINCIPAL]) & (cls == 4)
        axs[0].plot(w, np.median(X[m][:, keep], 0), color=CLASS_COLOURS["tarp"], lw=0.9, ls=":", label="tarp")
    axs[0].set_ylabel("Reflectance")
    axs[1].set_ylabel("Reflectance / spectrum mean")
    axs[0].set_title("(a) Median and interquartile range")
    axs[1].set_title("(b) Brightness-normalised shape")
    axs[2].set_title("(c) Shape, one line per visit")
    for a in axs:
        a.set_xlabel("Wavelength (nm)")
        a.set_xlim(400, 900)
        for x in (540, 675, 705):
            a.axvline(x, color="#bbbbbb", lw=0.5, zorder=0)
    axs[1].sharey(axs[2])
    h, l = axs[0].get_legend_handles_labels()
    fig.tight_layout(rect=(0, 0.08, 1, 1))
    fig.legend(h, l, loc="lower center", ncol=5, prop={"style": "italic", "size": 7}, handlelength=1.6,
               bbox_to_anchor=(0.5, 0.0))
    fig.savefig(OUT / "sp_fig_spectra.png", bbox_inches="tight")
    plt.close(fig)


# ---------------------------------------------------------------- gallery figure
def fig_gallery():
    res = json.loads((CACHE / "mounds.json").read_text())
    flagged = {(f["visit"], f["slot"]): f for f in json.loads((CACHE / "flagged.json").read_text())}
    rgbs = {s.key: np.array(Image.open(s.rgb)) for s in PRINCIPAL}
    per = {c: [] for c in SPECIES_CODES}
    for s in PRINCIPAL:
        for m in res[s.key]["mounds"]:
            if m["present"]:
                per[m["species_code"]].append((s, m))
    ncol = max(len(v) for v in per.values())
    fig, axs = plt.subplots(4, ncol, figsize=(7.2, 1.55), gridspec_kw={"wspace": 0.04, "hspace": 0.08})
    for i, code in enumerate(SPECIES_CODES):
        for j in range(ncol):
            a = axs[i, j]
            a.set_xticks([]); a.set_yticks([])
            for sp in a.spines.values():
                sp.set_visible(False)
            if j >= len(per[code]):
                continue
            s, m = per[code][j]
            r0, c0, h = int(m["row"]), int(m["col"]), 40
            crop = rgbs[s.key][max(r0 - h, 0):r0 + h, max(c0 - h, 0):c0 + h].astype(float)
            crop = np.clip(crop / max(np.percentile(crop, 99.5), 1) * 255, 0, 255).astype(np.uint8)
            a.imshow(crop)
            if (s.visit, m["slot"]) in flagged:
                a.add_patch(Rectangle((0, 0), crop.shape[1] - 1, crop.shape[0] - 1, fill=False,
                                      ec="#d00000", lw=1.6))
        axs[i, 0].set_ylabel(SPECIES[code].split()[0], fontsize=6.5, rotation=0, ha="right", va="center",
                             style="italic")
    fig.savefig(OUT / "sp_fig_gallery.png", bbox_inches="tight", dpi=300)
    plt.close(fig)


# ---------------------------------------------------------------- accuracy figure + tables
def fig_accuracy():
    r = json.loads((CACHE / "classify_results_clean.json").read_text())
    rp = json.loads((CACHE / "classify_results_plan.json").read_text())
    rn = json.loads((CACHE / "classify_results_nested.json").read_text())["models"]   # main LOVO result
    visits = [s.key for s in PRINCIPAL]
    fig, axs = plt.subplots(1, 2, figsize=(7.2, 2.6), gridspec_kw={"width_ratios": [1.25, 1]})
    ax = axs[0]
    greys = {"SAM": "#9a9a9a", "LDA": "#7a7a7a", "RF": "#5a5a5a", "MLP": "#3a3a3a", "SVM": "#257de0"}
    xs = np.arange(len(visits))
    for i, mname in enumerate(MODEL_ORDER):
        y = [rn[mname]["per_visit_oa"][v] for v in visits]
        off = (i - 2) * 0.12
        ax.plot(xs + off, y, "o", ms=4.2, color=greys[mname], mec="white", mew=0.6,
                label=mname, zorder=3 if mname == "SVM" else 2)
    ax.set_xticks(xs, visits)
    ax.set_ylabel("Pixel overall accuracy (held-out visit)")
    ax.set_ylim(0.4, 1.0)
    ax.yaxis.grid(True, color="#e6e6e6", lw=0.6)
    ax.set_axisbelow(True)
    ax.legend(ncol=5, fontsize=6.5, loc="lower center", bbox_to_anchor=(0.5, 1.0), handletextpad=0.1,
              columnspacing=0.9, borderaxespad=0.2)
    ax.set_title("(a) Leave-one-visit-out accuracy by classifier", pad=16)
    ax = axs[1]
    cm = np.array(rn["SVM"]["pooled"]["cm"], float)
    cmn = cm / cm.sum(1, keepdims=True)
    ax.imshow(cmn, cmap="Blues", vmin=0, vmax=1)
    for i in range(N_SP):
        for j in range(N_SP):
            ax.text(j, i, f"{100 * cmn[i, j]:.0f}", ha="center", va="center", fontsize=7.5,
                    color="white" if cmn[i, j] > 0.55 else INK)
    names = [SPECIES[c].split()[0] for c in SPECIES_CODES]
    ax.set_xticks(range(N_SP), names, rotation=30, ha="right", style="italic")
    ax.set_yticks(range(N_SP), names, style="italic")
    ax.set_xlabel("Predicted")
    ax.set_ylabel("Planned (mound label)")
    ax.set_title("(b) SVM, pooled held-out pixels (% of row)")
    fig.tight_layout()
    fig.savefig(OUT / "sp_fig_accuracy.png", bbox_inches="tight")
    plt.close(fig)
    # table: model comparison
    rows = [["model", "lovo_oa_all", "lovo_mf1_all", "lovo_mound_all", "lovo_oa_unflagged", "lovo_mf1_unflagged",
             "lovo_mound_unflagged", "lovo_oa_planlabels_training", "alt_oa_with_V01", "alt_oa_without_V01",
             "alt_mound_with_V01", "alt_mound_without_V01", "f1_SP1", "f1_SP2", "f1_SP3", "f1_SP4"]]
    for mname in MODEL_ORDER:
        L = rn[mname]
        A = r["alt"][mname]
        f1 = L["pooled_unflagged"]["f1"]
        rows.append([mname, L["pooled"]["oa"], L["pooled"]["macro_f1"], L["pooled"]["mound_acc"],
                     L["pooled_unflagged"]["oa"], L["pooled_unflagged"]["macro_f1"], L["pooled_unflagged"]["mound_acc"],
                     rp["lovo"][mname]["pooled"]["oa"],
                     A["with_V01"]["oa"], A["without_V01"]["oa"], A["with_V01"]["mound_acc"],
                     A["without_V01"]["mound_acc"], *f1])
    with open(OUT / "sp_table_models.csv", "w", newline="") as fh:
        csv.writer(fh).writerows([[f"{x:.4f}" if isinstance(x, float) else x for x in row] for row in rows])
    vrows = [["visit"] + MODEL_ORDER]
    for v in visits:
        vrows.append([v] + [f'{rn[m]["per_visit_oa"][v]:.4f}' for m in MODEL_ORDER])
    with open(OUT / "sp_table_visits.csv", "w", newline="") as fh:
        csv.writer(fh).writerows(vrows)


# ---------------------------------------------------------------- segmentation maps
def fig_segmaps():
    res = json.loads((CACHE / "mounds.json").read_text())
    summ = json.loads((CACHE / "segmap_summary.json").read_text())
    order = SPECIES_CODES + ["tarp", "soil"]
    cmap = ListedColormap([CLASS_COLOURS[c] for c in order] + ["#ffffff"])
    fig, axs = plt.subplots(1, len(SCENES), figsize=(7.2, 5.2))
    for ax, s in zip(axs, SCENES):
        fit = res[s.key]["fit"]
        pred = np.load(CACHE / f"segmap_{s.key}.npy")
        tarp = np.load(CACHE / f"tarp_{s.key}.npy")
        idx = np.where(pred == 255, 6, pred).astype(np.uint8)
        set_rotation(s.key, tarp)
        p_r = rotate_to_tarp(idx, fit, cval=6, key=s.key)
        t_r = rotate_to_tarp(tarp.astype(np.uint8), fit, key=s.key) > 0
        rs, cs = _crop_box(t_r, pad=14)
        ax.imshow(p_r[rs, cs], cmap=cmap, vmin=-0.5, vmax=6.5, interpolation="nearest")
        acc = summ[s.key]["mound_acc"]
        ax.set_title(f"{s.key.replace('V01alt', 'V01 alt.')}\n{100 * acc:.0f}% mounds", fontsize=7.5)
        map_marks(ax, 0.01 * STEP, 1, north_deg=_ROT[s.key], scale=(s is SCENES[0]))
        ax.set_xticks([]); ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_visible(False)
    extra = [Patch(fc=CLASS_COLOURS["tarp"], label="tarp"), Patch(fc=CLASS_COLOURS["soil"], label="soil")]
    species_legend(fig, extra=extra, loc="lower center", ncol=6, bbox_to_anchor=(0.5, -0.01))
    fig.subplots_adjust(left=0.01, right=0.995, top=0.92, bottom=0.07, wspace=0.05)
    fig.savefig(OUT / "sp_fig_segmaps.png", bbox_inches="tight")
    plt.close(fig)


# ---------------------------------------------------------------- beach figures
def _beach_rgb(hdr, step=4):
    import sys as _s
    _s.path.insert(0, str(Path(__file__).resolve().parents[1]))
    from algadron_hsi.io import open_cube
    cube = open_cube(hdr)
    p = CACHE / f"ql_{Path(hdr).stem.split('.')[0]}_s{step}.npy"
    if p.exists():
        q = np.load(p)
    else:
        from scenes import quicklook
        q = quicklook(cube, step)
        np.save(p, q)
    return q, cube


def _densest_window(mask, win):
    S = ndi.uniform_filter(mask.astype(np.float32), size=win, mode="constant")
    r, c = np.unravel_index(np.argmax(S), S.shape)
    r0 = int(np.clip(r - win // 2, 0, mask.shape[0] - win))
    c0 = int(np.clip(c - win // 2, 0, mask.shape[1] - win))
    return slice(r0, r0 + win), slice(c0, c0 + win)


def fig_beach():
    """Beach transfer: zoomed map, rejection vs pixel purity, physical indices vs plot ranges."""
    from matplotlib.colors import to_rgb
    from beach import FLIGHTS, UNKNOWN
    pur = json.loads((CACHE / "beach_purity.json").read_text())
    chk = json.loads((CACHE / "beach_check.json").read_text())
    name = "BlockB"
    from algadron_hsi.io import open_cube
    cube = open_cube(FLIGHTS[name])
    cmap_full = np.load(CACHE / f"beach_{name}_classes.npy")
    win = 500                                   # 10 m at 2 cm
    rs, cs = _densest_window(cmap_full > 0, win)
    sub = np.asarray(cube._memmap[rs, cs, :][:, :, [cube.band_index(640), cube.band_index(550), cube.band_index(460)]],
                     dtype=np.float32)
    valid = sub.sum(-1) > 0
    gain = 0.95 / np.percentile(sub[valid], 99.5)
    rgb = np.clip(sub * gain, 0, 1) ** 0.8
    rgb[~valid] = 1
    lab = cmap_full[rs, cs]
    over = 0.6 * rgb.mean(-1, keepdims=True) * np.ones(3) + 0.4
    over[~valid] = 1
    cols = {1: SPECIES_COLOURS["SP1"], 2: SPECIES_COLOURS["SP2"], 3: SPECIES_COLOURS["SP3"],
            4: SPECIES_COLOURS["SP4"], UNKNOWN: "#7a7a7a"}
    for k, col in cols.items():
        over[lab == k] = to_rgb(col)

    fig = plt.figure(figsize=(7.2, 5.0))
    gs = fig.add_gridspec(2, 3, height_ratios=[1.15, 1], hspace=0.7, wspace=0.75)
    a0, a1, a2 = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[0, 2])
    a0.imshow(rgb); a0.set_title("(a) Block B, true colour")
    a1.imshow(over); a1.set_title("(b) Transferred labels")
    for a in (a0, a1):
        a.set_xticks([]); a.set_yticks([])
        for sp in a.spines.values():
            sp.set_visible(False)
    # scale bar below the image, outside the photo
    a0.plot([0, 100], [win + 18, win + 18], color=INK, lw=2, clip_on=False, solid_capstyle="butt")
    a0.text(108, win + 18, "2 m", color=INK, ha="left", va="center", fontsize=7, clip_on=False)
    a0.set_ylim(win - 0.5, -0.5)
    map_marks(a0, 0.02, 2, scale=False, arrow_xy=(0.9, 0.86))
    h = [Patch(fc=SPECIES_COLOURS[c], label=SPECIES[c].split()[0]) for c in SPECIES_CODES] +         [Patch(fc="#7a7a7a", label="unknown")]
    a1.legend(handles=h, loc="upper center", bbox_to_anchor=(0.5, -0.01), ncol=3, fontsize=6.3,
              handlelength=1, columnspacing=0.8, prop={"style": "italic", "size": 6.3})

    # (c) rejected share and species mix vs NDVI bin, both blocks
    rowsA, rowsB = pur["beach"]["BlockA"], pur["beach"]["BlockB"]
    centers = np.array([np.mean(r["ndvi"]) for r in rowsB])
    xl = [f'{r["ndvi"][0]:.2f}–{min(r["ndvi"][1], 0.99):.2f}' if r["ndvi"][1] < 1 else f'≥{r["ndvi"][0]:.2f}' for r in rowsB]
    x = np.arange(len(rowsB))
    for off, rows, alpha, lbl in ((-0.2, rowsA, 0.5, "A"), (0.2, rowsB, 1.0, "B")):
        bottom = np.zeros(len(rows))
        unk = np.array([r["unknown_pct"] for r in rows])
        a2.bar(x + off, unk, 0.38, color="#7a7a7a", alpha=alpha, ec="white", lw=0.5)
        bottom += unk
        for k, code in enumerate(SPECIES_CODES):
            v = np.array([r["species_pct_of_accepted"][code] * (100 - r["unknown_pct"]) / 100 for r in rows])
            a2.bar(x + off, v, 0.38, bottom=bottom, color=SPECIES_COLOURS[code], alpha=alpha, ec="white", lw=0.5)
            bottom += v
        a2.text(x[-1] + off, 101, lbl, ha="center", va="bottom", fontsize=6.5)
    a2.set_xticks(x, xl, rotation=35, ha="right", fontsize=6.5)
    a2.set_xlabel("Pixel NDVI")
    a2.set_ylabel("% of pixels in bin")
    a2.set_ylim(0, 108)
    a2.set_title("(c) Rejection falls as pixels get purer")
    a2.spines[["top", "right"]].set_visible(False)

    # (d-f) physical indices: beach median per NDVI bin vs plot IQR per species
    lab_rng = chk["lab"]
    titles = {"GPI": "(d) Green-peak index", "BAI": "(e) Brown-algae index", "NIRS": "(f) NIR slope R860/R780"}
    # median index per NDVI bin is stored in beach_purity.json
    for j, idx in enumerate(("GPI", "BAI", "NIRS")):
        a = fig.add_subplot(gs[1, j])
        meds = []
        for k, code in enumerate(SPECIES_CODES):
            q1, med, q3 = lab_rng[code][idx]
            a.axhspan(q1, q3, color=SPECIES_COLOURS[code], alpha=0.16, lw=0)
            a.axhline(med, color=SPECIES_COLOURS[code], lw=1.2)
            meds.append((med, code))
        lo_ = min(lab_rng[c][idx][0] for c in SPECIES_CODES)
        hi_ = max(lab_rng[c][idx][2] for c in SPECIES_CODES)
        gap = 0.09 * (hi_ - lo_)
        ys = []
        for med, code in sorted(meds):
            y = med if not ys or med - ys[-1] >= gap else ys[-1] + gap
            ys.append(y)
            a.annotate(SPECIES[code].split()[0], xy=(1.0, med), xycoords=("axes fraction", "data"),
                       xytext=(1.03, y), textcoords=("axes fraction", "data"), color=INK, fontsize=5.8,
                       va="center", ha="left", style="italic", annotation_clip=False,
                       arrowprops=dict(arrowstyle="-", color=SPECIES_COLOURS[code], lw=0.6,
                                       shrinkA=0, shrinkB=0))
        for rows, ls, mk, lbl in ((rowsA, ":", "o", "beach A"), (rowsB, "-", "s", "beach B")):
            a.plot(x, [r["median_index_all"][idx] for r in rows], ls=ls, marker=mk, ms=3.2, color=INK, lw=1, label=lbl)
        a.set_xticks(x, [f'{c:.2f}' if c < 0.8 else "≥0.65" for c in centers], fontsize=6.3)
        a.set_xlim(-0.4, len(x) - 0.6)
        a.set_xlabel("Pixel NDVI (bin centre)")
        a.set_title(titles[idx])
        a.spines[["top", "right"]].set_visible(False)
        if j == 1:
            a.legend(fontsize=6.5, loc="upper center", bbox_to_anchor=(0.5, -0.32), ncol=2, frameon=False)
    fig.savefig(OUT / "sp_fig_beach.png", bbox_inches="tight")
    plt.close(fig)
    br = json.loads((CACHE / "beach_results.json").read_text())
    rows = [["block", "class", "pixels", "pct_of_vegetated", "area_m2"]]
    for blk, v in br["flights"].items():
        for k, c in v["cover"].items():
            rows.append([blk, k, c["pixels"], f'{c["pct_of_vegetated"]:.2f}', f'{c["area_m2"]:.2f}'])
    with open(OUT / "sp_table_beach.csv", "w", newline="") as fh:
        csv.writer(fh).writerows(rows)


def fig_beach_spectra():
    """Mean spectral shape of the beach pixels given each label, against the plot spread."""
    d = np.load(CACHE / "pixels.npz")
    X, cls, scene, keys, wl = d["X"], d["cls"], d["scene"], list(d["scene_keys"]), d["wl"]
    flag = flagged_mask(d["slot"], scene, keys)
    pr = np.isin(scene, [keys.index(s.key) for s in PRINCIPAL]) & ~flag
    pairs = feature_bands(wl)
    w = np.array([wl[p].mean() for p in pairs])
    gap = np.nonzero(np.diff(w) > 10)[0]           # O2-A gap: break the lines there
    def brk(y):
        return np.insert(w, gap + 1, np.nan), np.insert(y, gap + 1, np.nan)
    ang = {b: v["beach_vs_lab_shape_angle_deg"] for b, v in
           json.loads((CACHE / "beach_results.json").read_text())["flights"].items()}
    fig, axs = plt.subplots(1, 4, figsize=(7.2, 2.15), sharey=True)
    for k, code in enumerate(SPECIES_CODES):
        a = axs[k]
        F = features(X[pr & (cls == k)], pairs)
        q1, q3 = np.percentile(F, [5, 95], 0)
        col = SPECIES_COLOURS[code]
        a.fill_between(*brk(q1), brk(q3)[1], color=col, alpha=0.2, lw=0)
        a.plot(*brk(F.mean(0)), color=col, lw=1.5)
        for blk, ls in (("BlockA", (0, (1.2, 1.2))), ("BlockB", (0, (4, 1.5)))):
            bm = np.load(CACHE / f"beach_{blk}_species_means.npy")[k]
            if np.any(bm):
                a.plot(*brk(bm), color=INK, lw=0.9, ls=ls)
        a.set_title(SPECIES[code], style="italic", fontsize=7.5, pad=12)
        a.text(0.5, 1.02, f"angle to plot mean: A {ang['BlockA'][k]:.1f}°, B {ang['BlockB'][k]:.1f}°",
               transform=a.transAxes, ha="center", va="bottom", fontsize=6.3, color="#555555")
        a.set_xlabel("Wavelength (nm)")
        a.set_xlim(400, 900); a.set_xticks([400, 550, 700, 850])
        a.spines[["top", "right"]].set_visible(False)
    axs[0].set_ylabel("Reflectance / spectrum mean")
    h = [Patch(fc="#999999", alpha=0.35, label="plots, 5–95% of pixels"),
         Line2D([], [], color="#777777", lw=1.5, label="plots, mean"),
         Line2D([], [], color=INK, lw=0.9, ls=(0, (1.2, 1.2)), label="beach A, mean of pixels given this label"),
         Line2D([], [], color=INK, lw=0.9, ls=(0, (4, 1.5)), label="beach B, mean")]
    fig.tight_layout(rect=(0, 0.1, 1, 1))
    fig.legend(handles=h, loc="lower center", ncol=4, fontsize=6.8, bbox_to_anchor=(0.5, 0.0), handlelength=2.2)
    fig.savefig(OUT / "sp_fig_beach_spectra.png", bbox_inches="tight")
    plt.close(fig)


def fig_openset():
    """Open-set distance d2: held-out plot pixels against beach pixels of different purity."""
    from beach_purity import BINS
    z = np.load(CACHE / "openset_dist.npz")
    thr = json.loads((CACHE / "beach_results.json").read_text())["d2_threshold"]
    d2b = np.concatenate([z["BlockA_d2"], z["BlockB_d2"]])
    ndb = np.concatenate([z["BlockA_ndvi"], z["BlockB_ndvi"]])
    edges = np.logspace(0, 4, 60)
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 2.6), gridspec_kw={"width_ratios": [1.25, 1], "wspace": 0.3})
    seq = ["#6baed6", "#6baed6", "#6baed6", "#3182bd", "#08519c"]   # one hue, light = mixed, dark = pure
    for j, (lo, hi) in enumerate(zip(BINS[:-1], BINS[1:])):
        m = (ndb >= lo) & (ndb < hi)
        lab = f"beach, NDVI {lo:.2f}–{hi:.2f}" if hi < 1 else f"beach, NDVI ≥ {lo:.2f}"
        if j in (0, 4):
            a.hist(d2b[m], edges, density=False, weights=np.full(m.sum(), 100 / m.sum()),
                   histtype="step", color=seq[j], lw=1.4, label=lab)
    a.hist(z["lab_ok"], edges, weights=np.full(len(z["lab_ok"]), 100 / len(z["lab_ok"])),
           histtype="stepfilled", color="#bbbbbb", alpha=0.6, lw=0, label="plots, held-out visit, correct")
    a.hist(z["lab_bad"], edges, weights=np.full(len(z["lab_bad"]), 100 / len(z["lab_bad"])),
           histtype="step", color=INK, lw=0.9, ls="--", label="plots, held-out visit, wrong")
    a.axvline(thr, color="#c0392b", lw=1.0)
    a.set_xscale("log"); a.set_xlim(1, 1e4)
    a.set_xlabel("Squared Mahalanobis distance $d^2$ to the predicted species")
    a.set_ylabel("% of pixels per bin")
    a.set_title("(a) Distance to the predicted species")
    a.spines[["top", "right"]].set_visible(False)
    a.plot([], [], color="#c0392b", lw=1.0, label=f"rejection threshold ({thr:.1f})")
    a.legend(loc="upper center", bbox_to_anchor=(0.5, -0.24), ncol=2, fontsize=6.5, handlelength=1.8)
    # (b) median and IQR of d2 per NDVI bin, per block
    x = np.arange(len(BINS) - 1)
    for off, blk, mk in ((-0.12, "BlockA", "o"), (0.12, "BlockB", "s")):
        d2, nd = z[f"{blk}_d2"], z[f"{blk}_ndvi"]
        q = np.array([np.percentile(d2[(nd >= lo) & (nd < hi)], [25, 50, 75]) for lo, hi in zip(BINS[:-1], BINS[1:])])
        b.vlines(x + off, q[:, 0], q[:, 2], color=INK if blk == "BlockB" else "#8a8a8a", lw=1.6)
        b.plot(x + off, q[:, 1], mk, color=INK if blk == "BlockB" else "#8a8a8a", ms=4.5, mec="white", mew=0.6,
               label=f"beach {blk[-1]}, median and IQR")
    lq = np.percentile(z["lab_ok"], [25, 50, 75])
    b.axhspan(lq[0], lq[2], color="#bbbbbb", alpha=0.5, lw=0, label="plots, held-out correct, IQR")
    b.axhline(thr, color="#c0392b", lw=1.0, label="rejection threshold")
    b.set_yscale("log")
    b.set_yticks([10, 20, 50, 100, 200], ["10", "20", "50", "100", "200"])
    b.minorticks_off()
    b.set_xticks(x, [f"{lo:.2f}–{hi:.2f}" if hi < 1 else f"≥{lo:.2f}" for lo, hi in zip(BINS[:-1], BINS[1:])],
                 rotation=30, ha="right", fontsize=6.5)
    b.set_xlim(-0.5, len(x) - 0.5)
    b.set_xlabel("Pixel NDVI")
    b.set_ylabel("$d^2$")
    b.set_title("(b) Purer beach pixels lie closer to the plots")
    b.spines[["top", "right"]].set_visible(False)
    b.legend(loc="upper center", bbox_to_anchor=(0.5, -0.36), ncol=2, fontsize=6.5, handlelength=1.6)
    fig.savefig(OUT / "sp_fig_openset.png", bbox_inches="tight")
    plt.close(fig)


def fig_workflow():
    """Processing chain from the controlled plots to the beach."""
    from matplotlib.patches import FancyBboxPatch
    fig, ax = plt.subplots(figsize=(7.2, 3.7))
    ax.set_xlim(0, 100); ax.set_ylim(-3, 51); ax.axis("off")
    W, H = 15.3, 13.5
    cx = [8 + i * 16.8 for i in range(6)]
    yt, ym, yb = 37.0, 20.5, 4.4
    plot_fc, beach_fc = "#eef5ee", "#eaf1f8"
    def box(i, y, title, body, fc):
        x0 = cx[i] - W / 2
        ax.add_patch(FancyBboxPatch((x0, y - H / 2), W, H, boxstyle="round,pad=0,rounding_size=1.2",
                                    fc=fc, ec="#8a8a8a", lw=0.6))
        ax.text(cx[i], y + H / 2 - 1.5, title, ha="center", va="top", fontsize=6.1, weight="bold")
        ax.text(cx[i], y + H / 2 - 5.0, body, ha="center", va="top", fontsize=5.7, linespacing=1.3)
    def arrow(p0, p1, conn="arc3"):
        ax.annotate("", xy=p1, xytext=p0, arrowprops=dict(arrowstyle="-|>", color="#555555", lw=0.8,
                                                         shrinkA=0, shrinkB=0, mutation_scale=7,
                                                         connectionstyle=conn))
    ax.text(0.5, 50.5, "Controlled plots, 1 cm (September–October 2026)", ha="left", va="top", fontsize=7.5,
            weight="bold", color="#2e6b35")
    top = [("Scenes", "V01–V05 principal\nand V01alt"),
           ("Mound location", "angle to the tarp,\nrow tracking,\nlinked to the plan"),
           ("Core pixels", "3 cm erosion\nof each mound"),
           ("Features", "400–900 nm,\nO$_2$-A band out,\n114 shape values"),
           ("Classifiers", "SAM, LDA, RF,\nMLP, SVM"),
           ("Validation", "LOVO and ALT,\nmound majority\nvote")]
    for i, (t, bdy) in enumerate(top):
        box(i, yt, t, bdy, plot_fc)
        if i:
            arrow((cx[i - 1] + W / 2, yt), (cx[i] - W / 2, yt))
    box(3, ym, "Segmentation", "six classes, on\nscenes unseen\nin training", plot_fc)
    box(5, ym, "Label audit", "3 models reject\nthe plan, SVM\nvote ≥ 0.8: mound\nout of training", plot_fc)
    arrow((cx[4] - 4, yt - H / 2), (cx[3] + W / 2, ym), conn="angle,angleA=-90,angleB=180,rad=0")
    arrow((cx[5], yt - H / 2), (cx[5], ym + H / 2))
    arrow((cx[5] - W / 2, ym), (cx[4] + 4.5, yt - H / 2), conn="angle,angleA=180,angleB=-90,rad=0")
    ax.plot([0.5, 99.5], [12.4, 12.4], color="#bbbbbb", lw=0.6, ls=(0, (3, 2)))
    ax.text(0.5, 10.8, "Beach survey, 2 cm\nPraia da Ladeira\nApril 2026", ha="left", va="top", fontsize=7.5,
            weight="bold", color="#2d5d8a", linespacing=1.25)
    bottom = [(2, "Mosaics", "Blocks A and B,\nsame low tide"),
              (3, "Vegetation", "NDVI ≥ 0.25"),
              (4, "Species model", "SVM trained on\nthe five visits,\nopen-set rule ($d^2$)"),
              (5, "Label-free checks", "GPI, BAI and\nNIR slope by\nNDVI bin; a\nvisible-only SVM")]
    for j, (i, t, bdy) in enumerate(bottom):
        box(i, yb, t, bdy, beach_fc)
        if j:
            arrow((cx[i - 1] + W / 2, yb), (cx[i] - W / 2, yb))
    arrow((cx[4] + 1, yt - H / 2), (cx[4] + 1, yb + H / 2))
    fig.savefig(OUT / "sp_fig_workflow.png", bbox_inches="tight")
    plt.close(fig)


ALL = {"plots": fig_plots, "spectra": fig_spectra, "gallery": fig_gallery, "accuracy": fig_accuracy,
       "segmaps": fig_segmaps, "beach": fig_beach, "beach_spectra": fig_beach_spectra,
       "openset": fig_openset, "workflow": fig_workflow}

if __name__ == "__main__":
    style()
    for name in (sys.argv[1:] or ALL):
        try:
            ALL[name]()
            print("ok", name)
        except FileNotFoundError as e:
            print("skip", name, e)
