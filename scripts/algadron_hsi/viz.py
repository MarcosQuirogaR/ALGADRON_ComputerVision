"""Shared plotting helpers for consistent, publication-quality figures."""

from __future__ import annotations

from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np

CLASS_NAMES = ["green algae", "brown algae", "red algae", "seagrass",
               "sediment", "water", "foam"]
CLASS_COLORS = ["#2ca02c", "#8c564b", "#d62728", "#17becf",
                "#e0c068", "#1f77b4", "#f5f5f5"]


def use_paper_style() -> None:
    mpl.rcParams.update({
        "figure.dpi": 150,
        "savefig.dpi": 300,
        "font.family": "serif",
        "font.size": 9,
        "axes.titlesize": 9,
        "axes.labelsize": 9,
        "axes.grid": True,
        "grid.alpha": 0.25,
        "image.cmap": "viridis",
    })


def save(fig: plt.Figure, out_path: str | Path) -> Path:
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.tight_layout()
    fig.savefig(out_path, bbox_inches="tight")
    plt.close(fig)
    return out_path


def stretch(image: np.ndarray, p_low: float = 2, p_high: float = 98) -> np.ndarray:
    """Percentile contrast stretch to [0, 1], ignoring NaN."""
    finite = np.isfinite(image)
    if not finite.any():
        return np.zeros_like(image)
    lo, hi = np.nanpercentile(image[finite], [p_low, p_high])
    return np.clip((image - lo) / (hi - lo + 1e-12), 0, 1)


# Longest display edge for full-scene raster panels. The figures are printed a
# few centimetres wide, so decimating to this size is visually lossless while
# keeping the displayed array bounded no matter how large the mosaic is.
MAX_DISPLAY_EDGE = 1600


def display_step(n_rows: int, n_cols: int,
                 max_edge: int = MAX_DISPLAY_EDGE) -> int:
    """Decimation stride that brings a raster within `max_edge` on its long side."""
    return max(1, int(np.ceil(max(n_rows, n_cols) / max_edge)))


def for_display(array: np.ndarray, max_edge: int = MAX_DISPLAY_EDGE) -> np.ndarray:
    """Decimated view of a (possibly memory-mapped) raster, safe to plot.

    Slicing a memory-mapped array with a stride reads only the sampled elements,
    so this never materialises the full-resolution raster in memory.
    """
    step = display_step(array.shape[0], array.shape[1], max_edge)
    return np.asarray(array[::step, ::step])


def map_marks(ax, px_m: float, bar_m: float, north_deg: float = 0.0,
              bar_xy=(0.06, 0.04), arrow_xy=(0.86, 0.88), fontsize: float = 6.5,
              scale: bool = True) -> None:
    """Scale bar (data units of `px_m` metres per pixel) and north arrow on an image axis.

    `north_deg` is the counter-clockwise rotation applied to a north-up raster before display
    (0 for UTM rasters shown as stored); the arrow then points to grid north.
    """
    import math
    import matplotlib.patheffects as pe
    halo = [pe.withStroke(linewidth=2.2, foreground="white")]
    if scale:
        x0, x1 = ax.get_xlim()
        y0, y1 = ax.get_ylim()
        n = bar_m / px_m
        bx = x0 + bar_xy[0] * (x1 - x0)
        by = y0 + bar_xy[1] * (y1 - y0)
        ax.plot([bx, bx + n], [by, by], color="black", lw=2, solid_capstyle="butt",
                path_effects=[pe.withStroke(linewidth=3.6, foreground="white")])
        lab = f"{bar_m:g} m"
        ax.annotate(lab, (bx + n / 2, by), xytext=(0, 2.5), textcoords="offset points",
                    ha="center", va="bottom", fontsize=fontsize, path_effects=halo)
    a = math.radians(north_deg)
    ux, uy = -math.sin(a), math.cos(a)
    dx, dy = ux * 15, uy * 15
    ax.annotate("", xy=arrow_xy, xycoords="axes fraction", xytext=(-dx, -dy),
                textcoords="offset points",
                arrowprops=dict(arrowstyle="-|>", color="black", lw=1.2, mutation_scale=9,
                                shrinkA=0, shrinkB=0,
                                path_effects=[pe.withStroke(linewidth=2.6, foreground="white")]))
    ax.annotate("N", arrow_xy, xycoords="axes fraction", xytext=(ux * 6, uy * 6),
                textcoords="offset points", ha="center", va="center", fontsize=fontsize,
                fontweight="bold", path_effects=halo)
