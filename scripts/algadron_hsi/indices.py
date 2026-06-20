"""Radiometric index stack for intertidal macroalgae.

Each index is defined by the wavelengths it needs and a function of the
corresponding bands. Wavelengths are resolved to the nearest available band at
evaluation time, so the stack is sensor-agnostic within the VNIR range.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Callable

import numpy as np

from .io import EnviCube

_EPS = 1e-6


def _nd(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    return (a - b) / (a + b + _EPS)


@dataclass
class IndexDefinition:
    name: str
    wavelengths: tuple[float, ...]
    func: Callable[..., np.ndarray]
    target: str = ""
    caveat: str = ""


# The long-wavelength anchor for the baseline/water indices. The per-band
# coefficient of variation of these scenes rises sharply beyond ~900 nm, where
# liquid-water absorption and falling sensor SNR dominate, so indices that need a
# long anchor take it at the top of the *reliable* range rather than at the very
# end of the sensor's span.
_NIR_ANCHOR = 900.0

# Each func receives reflectance bands in the order of `wavelengths`.
INDEX_DEFINITIONS: list[IndexDefinition] = [
    IndexDefinition("NDVI", (800, 670), lambda nir, red: _nd(nir, red),
                    "General photosynthetic cover"),
    IndexDefinition("NDRE", (750, 705), lambda re2, re1: _nd(re2, re1),
                    "Red-edge chlorophyll"),
    IndexDefinition("ChlRE", (750, 705), lambda re2, re1: re2 / (re1 + _EPS) - 1.0,
                    "Chlorophyll concentration"),
    IndexDefinition("GNDVI", (750, 550), lambda nir, grn: _nd(nir, grn),
                    "Canopy chlorophyll"),
    IndexDefinition("EVI", (800, 670, 480),
                    lambda nir, red, blue: 2.5 * (nir - red) / (nir + 6 * red - 7.5 * blue + 1 + _EPS),
                    "Structure, glint-robust"),
    IndexDefinition("OSAVI", (800, 670),
                    lambda nir, red: 1.16 * (nir - red) / (nir + red + 0.16 + _EPS),
                    "Substrate-adjusted cover"),
    IndexDefinition("PRI", (531, 570), lambda g1, g2: _nd(g1, g2),
                    "Xanthophyll / light use"),
    IndexDefinition("BAI", (570, 520), lambda y, b: _nd(y, b),
                    "Brown-algae (fucoxanthin)"),
    # MPRI is the green-red modified photochemical reflectance index. It was
    # previously defined with PRI's own band pair, which made the two indices
    # numerically identical and the stack one feature smaller than reported.
    IndexDefinition("MPRI", (550, 670), lambda grn, red: _nd(grn, red),
                    "Pigment contrast (green-red)"),
    IndexDefinition("FAI_nir", (860, 645, _NIR_ANCHOR),
                    lambda nir, red, nir2: nir - (red + (nir2 - red)
                                                  * (860 - 645) / (_NIR_ANCHOR - 645)),
                    "Floating / emergent algae",
                    "NIR-only adaptation: the sensor does not reach the 1240 nm "
                    "band of the canonical formulation."),
    IndexDefinition("MNDWI", (550, _NIR_ANCHOR), lambda grn, nir2: _nd(grn, nir2),
                    "Open-water enhancement",
                    "NIR substituted for the canonical SWIR band, which the "
                    "sensor does not cover."),
    IndexDefinition("NDWI", (560, 860), lambda grn, nir: _nd(grn, nir),
                    "Surface wetness"),
]


def compute_indices(cube: EnviCube, names: list[str] | None = None,
                    valid: np.ndarray | None = None) -> dict[str, np.ndarray]:
    """Compute the requested indices as full (n_rows, n_cols) maps.

    Every band needed by the selected indices is gathered in a single blocked
    pass over the cube, so the whole stack costs one sequential traversal rather
    than one strided traversal per band.

    Pixels outside `valid` are set to NaN in every output map. `valid` defaults
    to `cube.scene_valid_mask()`, the framework-wide definition of a surveyed
    pixel, so that index-derived coverage fractions share their denominator with
    the unmixing stages. Pass an explicit mask to reuse one already computed.
    """
    selected = (INDEX_DEFINITIONS if names is None
                else [d for d in INDEX_DEFINITIONS if d.name in names])

    needed = sorted({wl for d in selected for wl in d.wavelengths})
    band_cache = cube.read_bands(needed)

    if valid is None:
        valid = cube.scene_valid_mask()
    nodata = ~valid

    maps: dict[str, np.ndarray] = {}
    for d in selected:
        bands = [band_cache[wl] for wl in d.wavelengths]
        with np.errstate(divide="ignore", invalid="ignore"):
            result = d.func(*bands).astype(np.float32)
        result[nodata] = np.nan
        maps[d.name] = result
    return maps
