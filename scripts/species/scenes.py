"""Scene registry for the controlled-plot campaign (Ourense, Sep-Oct 2026).

Each entry points at one Stage-5 reflectance mosaic delivered by ANFACO-CECOPESCA
(ENVI BIP float32, 300 bands, 1 cm grid, EPSG:32629). `role` follows the
delivery: five principal scenes, one per visit, and one alternative pass of V01
over the same mounds (not an independent sample).
"""

from __future__ import annotations

import os
import sys
from dataclasses import dataclass
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from algadron_hsi.io import EnviCube, open_cube  # noqa: E402

LAB_ROOT = Path(os.environ.get(
    "ALGADRON_LAB",
    r"C:\Users\Marcos\Offline Data\ALGADRON\hyperspectral\lab"))
BEACH_ROOT = Path(os.environ.get(
    "ALGADRON_BEACH",
    r"C:\Users\Marcos\Offline Data\ALGADRON\hyperspectral"))
CACHE = Path(os.environ.get(
    "ALGADRON_CACHE", r"C:\Users\Marcos\Offline Data\ALGADRON\cache\species"))
HERE = Path(__file__).resolve().parent
PLAN_CSV = HERE / "mounting_plan_v1_0_8.csv"

SPECIES = {
    "SP1": "Ulva spp.",
    "SP2": "Saccorhiza polyschides",
    "SP3": "Codium spp.",
    "SP4": "Gongolaria baccata",
}
SPECIES_CODES = list(SPECIES)
# Categorical palette validated for colour-vision deficiency (dataviz validator, all pairs);
# hues keep a loose link to the thalli: green Ulva, golden Saccorhiza, blue Codium, magenta Gongolaria.
SPECIES_COLOURS = {"SP1": "#008a17", "SP2": "#f2a600", "SP3": "#257de0", "SP4": "#e24d8b"}
CLASS_COLOURS = {**SPECIES_COLOURS, "tarp": "#4d4d4d", "soil": "#cdbb9b", "unknown": "#b0b0b0"}


@dataclass(frozen=True)
class Scene:
    key: str          # e.g. "V02"
    visit: str        # plan visit id
    date: str
    role: str         # "principal" | "alternative"
    folder: str
    zone: str

    @property
    def hdr(self) -> Path:
        sub = "principales" if self.role == "principal" else "alternativas"
        return LAB_ROOT / sub / self.folder / "stage5" / f"Zona_Captura_{self.zone}_mosaic.bip.hdr"

    @property
    def rgb(self) -> Path:
        return self.hdr.parent / f"Zona_Captura_{self.zone}_mosaic_rgb.tif"

    def open(self) -> EnviCube:
        return open_cube(self.hdr)


SCENES = [
    Scene("V01", "V01", "2026-09-24", "principal", "ourense_2026_v01_15m_1cm_cubos_17-19_final", "17-19"),
    Scene("V02", "V02", "2026-10-01", "principal", "ourense_2026_v02_15m_1cm_final", "10-12"),
    Scene("V03", "V03", "2026-10-13", "principal", "ourense_2026_v03_15m_1cm_final_manual", "15-17"),
    Scene("V04", "V04", "2026-10-15", "principal", "ourense_2026_v04_15m_1cm_final", "7-9"),
    Scene("V05", "V05", "2026-10-20", "principal", "ourense_2026_v05_15m_1cm_final_manual", "12-14"),
    Scene("V01alt", "V01", "2026-09-24", "alternative", "ourense_2026_v01_15m_1cm_cubos_14-16_final", "14-16"),
]
SCENE_BY_KEY = {s.key: s for s in SCENES}
PRINCIPAL = [s for s in SCENES if s.role == "principal"]


def load_plan():
    import csv
    with open(PLAN_CSV, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def quicklook(cube: EnviCube, step: int = 4) -> np.ndarray:
    """Spatially decimated copy of the cube, (rows/step, cols/step, bands) float32."""
    out = []
    rows = cube.rows_per_block()
    rows -= rows % step
    for rsl, block in cube.iter_blocks(block_rows=max(step, rows)):
        b = block.reshape(rsl.stop - rsl.start, cube.n_cols, cube.n_bands)
        out.append(np.array(b[::step, ::step]))
    return np.concatenate(out, axis=0)


def cached_quicklook(scene: Scene, step: int = 4) -> np.ndarray:
    CACHE.mkdir(parents=True, exist_ok=True)
    p = CACHE / f"ql_{scene.key}_s{step}.npy"
    if p.exists():
        return np.load(p)
    q = quicklook(scene.open(), step)
    np.save(p, q)
    return q
