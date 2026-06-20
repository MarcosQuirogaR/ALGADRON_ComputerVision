"""Scene-keyed locations for the intermediates shared between pipeline stages.

Every cached intermediate is named after the scene that produced it. Keying only
on the output directory would let a second scene silently inherit the first
scene's endmembers or transform, which fails quietly and produces plausible but
wrong abundances.
"""

from __future__ import annotations

from pathlib import Path

from .io import EnviCube


def endmembers_path(out_dir: str | Path, cube: EnviCube) -> Path:
    """Endmember spectra in canonical class order, (p, n_bands) float32."""
    return Path(out_dir) / f"endmembers_{cube.scene_key}.npy"


def abundance_path(out_dir: str | Path, cube: EnviCube) -> Path:
    """On-disk abundance cube, (n_rows, n_cols, p) float32 memmap."""
    return Path(out_dir) / f"abundance_{cube.scene_key}.npy"


def residual_path(out_dir: str | Path, cube: EnviCube) -> Path:
    """On-disk relative reconstruction residual, (n_rows, n_cols) float32 memmap."""
    return Path(out_dir) / f"residual_{cube.scene_key}.npy"
