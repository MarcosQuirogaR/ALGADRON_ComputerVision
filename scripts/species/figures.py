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
    visits = [s.key for s in PRINCIPAL]
    fig, axs = plt.subplots(1, 2, figsize=(7.2, 2.6), gridspec_kw={"width_ratios": [1.25, 1]})
    ax = axs[0]
    greys = {"SAM": "#9a9a9a", "LDA": "#7a7a7a", "RF": "#5a5a5a", "MLP": "#3a3a3a", "SVM": "#257de0"}
    xs = np.arange(len(visits))
    for i, mname in enumerate(MODEL_ORDER):
        y = [r["lovo"][mname]["per_visit"][v]["oa"] for v in visits]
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
    cm = np.array(r["lovo"]["SVM"]["pooled_unflagged"]["cm"], float)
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
        L = r["lovo"][mname]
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
        vrows.append([v] + [f'{r["lovo"][m]["per_visit"][v]["oa"]:.4f}' for m in MODEL_ORDER])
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
    gs = fig.add_gridspec(2, 3, height_ratios=[1.15, 1], hspace=0.7, wspace=0.55)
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
    titles = {"GPI": "(d) Green-peak index", "BAI": "(e) Brown-algae index", "NIRS": "(f) NIR slope R860/R760"}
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
    d = np.load(CACHE / "pixels.npz")
    wl = d["wl"]
    pairs = feature_bands(wl)
    w = np.array([wl[p].mean() for p in pairs])
    lab = np.load(CACHE / "lab_species_means.npy")
    fig, axs = plt.subplots(1, 4, figsize=(7.2, 1.9), sharey=True)
    for k, code in enumerate(SPECIES_CODES):
        a = axs[k]
        a.plot(w, lab[k], color=SPECIES_COLOURS[code], lw=1.4, label="controlled plots")
        for blk, ls in (("BlockA", ":"), ("BlockB", "--")):
            bm = np.load(CACHE / f"beach_{blk}_species_means.npy")[k]
            if np.all(bm == 0):
                continue
            a.plot(w, bm, color=INK, lw=0.9, ls=ls, label=f"beach {blk[-1]}")
        a.set_title(SPECIES[code], style="italic")
        a.set_xlabel("Wavelength (nm)")
        a.set_xlim(400, 900)
    axs[0].set_ylabel("Reflectance / mean")
    axs[0].legend(fontsize=6, loc="upper left")
    fig.tight_layout()
    fig.savefig(OUT / "sp_fig_beach_spectra.png", bbox_inches="tight")
    plt.close(fig)


ALL = {"plots": fig_plots, "spectra": fig_spectra, "gallery": fig_gallery, "accuracy": fig_accuracy,
       "segmaps": fig_segmaps, "beach": fig_beach, "beach_spectra": fig_beach_spectra}

if __name__ == "__main__":
    style()
    for name in (sys.argv[1:] or ALL):
        try:
            ALL[name]()
            print("ok", name)
        except FileNotFoundError as e:
            print("skip", name, e)
