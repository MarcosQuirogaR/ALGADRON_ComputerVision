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
