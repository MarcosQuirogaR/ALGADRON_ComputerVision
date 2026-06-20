"""Streaming I/O for ENVI band-interleaved-by-pixel (BIP) hyperspectral cubes.

The reader memory-maps the binary cube and exposes it through a row-block
iterator whose block height is derived from a byte budget rather than fixed in
rows. Working memory is therefore bounded by that budget and independent of the
scene extent in either direction. Fixing the row count instead would leave the
working set proportional to the width of the mosaic, which for this survey means
a 256-row block of 1.08 GB.
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path
from typing import Iterator, Sequence

import numpy as np

# Working-memory budget for one streaming block, in bytes. Every stage inherits
# it, so this constant is the framework's memory envelope: the figure the
# scalability claim is about, and the one to change if a smaller machine is the
# target.
_TARGET_BLOCK_BYTES = 256 * 1024 ** 2

# ENVI "data type" code -> numpy dtype.
_ENVI_DTYPE = {
    1: np.uint8, 2: np.int16, 3: np.int32, 4: np.float32,
    5: np.float64, 12: np.uint16, 13: np.uint32, 14: np.int64, 15: np.uint64,
}


def _parse_header(hdr_path: Path) -> dict:
    """Parse an ENVI .hdr file into a dictionary, expanding brace-lists."""
    text = hdr_path.read_text(encoding="utf-8", errors="ignore")
    # Collapse brace-delimited lists onto a single logical line.
    fields: dict[str, str] = {}
    for match in re.finditer(r"^\s*([\w ]+?)\s*=\s*(\{.*?\}|.+?)\s*$",
                             text, flags=re.MULTILINE | re.DOTALL):
        key = match.group(1).strip().lower()
        value = match.group(2).strip()
        fields[key] = value
    return fields


def _parse_float_list(raw: str) -> np.ndarray:
    return np.array([float(v) for v in raw.strip("{} \n").split(",") if v.strip()])


def _pixel_size_from_map_info(map_info: str | None) -> tuple[float, float]:
    """Return (x_size, y_size) ground pixel dimensions from an ENVI map-info string."""
    if not map_info:
        return (1.0, 1.0)
    parts = [p.strip() for p in map_info.strip("{} ").split(",")]
    # Canonical layout: name, ref_x, ref_y, map_x, map_y, x_size, y_size, ...
    try:
        return (abs(float(parts[5])), abs(float(parts[6])))
    except (IndexError, ValueError):
        return (1.0, 1.0)


@dataclass
class EnviCube:
    """A memory-mapped ENVI BIP reflectance cube with streaming access."""

    path: Path
    n_rows: int
    n_cols: int
    n_bands: int
    wavelengths: np.ndarray          # (n_bands,) centre wavelengths in nm
    pixel_size: tuple[float, float]  # (x, y) ground size of one pixel
    _memmap: np.memmap               # shape (n_rows, n_cols, n_bands)

    @property
    def pixel_area(self) -> float:
        """Ground area of a single pixel in the map units (m^2 for a UTM grid)."""
        return float(self.pixel_size[0] * self.pixel_size[1])

    @property
    def scene_key(self) -> str:
        """Stable identifier for this scene, used to key cached intermediates."""
        return self.path.name.split(".")[0]

    def band_index(self, wavelength_nm: float) -> int:
        """Index of the band whose centre is nearest a target wavelength."""
        return int(np.argmin(np.abs(self.wavelengths - wavelength_nm)))

    def rows_per_block(self, target_bytes: int = _TARGET_BLOCK_BYTES) -> int:
        """Row count whose float32 block stays within `target_bytes`.

        A block holds `rows * n_cols * n_bands` float32 values, so fixing the row
        count instead would make the working set scale with the width of the
        mosaic: at this survey's 3103 columns and 300 bands, a 256-row block is
        1.08 GB. Sizing the block from a byte budget keeps the memory envelope
        fixed and explicit, and independent of the scene extent in either
        direction.
        """
        row_bytes = self.n_cols * self.n_bands * 4
        return max(1, int(target_bytes // max(row_bytes, 1)))

    def iter_blocks(self, block_rows: int | None = None,
                    target_bytes: int = _TARGET_BLOCK_BYTES
                    ) -> Iterator[tuple[slice, np.ndarray]]:
        """Yield (row_slice, block) where block is (rows*n_cols, n_bands) float32.

        With `block_rows` left unset the block height is derived from
        `target_bytes`, so the working set is bounded by that budget rather than
        by the shape of the scene.
        """
        if block_rows is None:
            block_rows = self.rows_per_block(target_bytes)
        for r0 in range(0, self.n_rows, block_rows):
            r1 = min(r0 + block_rows, self.n_rows)
            block = np.asarray(self._memmap[r0:r1], dtype=np.float32)
            yield slice(r0, r1), block.reshape(-1, self.n_bands)

    def read_bands(self, wavelengths_nm: Sequence[float],
                   block_rows: int | None = None) -> dict[float, np.ndarray]:
        """Read several bands in a single blocked pass over the cube.

        A BIP cube stores each pixel's full spectrum contiguously, so slicing a
        single band as `memmap[:, :, idx]` walks the entire file with a stride of
        `n_bands`. Doing that once per wavelength costs one full traversal per
        band. This method instead streams the cube once in row-blocks and gathers
        every requested band from each block, so the whole stack costs a single
        sequential pass regardless of how many wavelengths are asked for.

        Returns a dict keyed by the *requested* wavelength (not the band centre),
        each value a (n_rows, n_cols) float32 array.
        """
        requested = list(wavelengths_nm)
        if not requested:
            return {}
        indices = np.array([self.band_index(wl) for wl in requested], dtype=int)
        out = np.empty((self.n_rows, self.n_cols, indices.size), dtype=np.float32)
        for rsl, block in self.iter_blocks(block_rows):
            gathered = block[:, indices]
            out[rsl] = gathered.reshape(rsl.stop - rsl.start, self.n_cols, indices.size)
        return {wl: out[:, :, j] for j, wl in enumerate(requested)}

    def read_band(self, wavelength_nm: float) -> np.ndarray:
        """Read a single band as a (n_rows, n_cols) array, selected by wavelength.

        Prefer `read_bands` when more than one band is needed: reading bands one
        at a time costs a full strided traversal of the cube per band.
        """
        return self.read_bands([wavelength_nm])[wavelength_nm]

    def valid_mask(self, block: np.ndarray) -> np.ndarray:
        """Boolean mask of surveyed pixels in a flattened block: finite and not all-zero."""
        finite = np.isfinite(block).all(axis=1)
        nonzero = np.any(block != 0.0, axis=1)
        return finite & nonzero

    def scene_valid_mask(self, block_rows: int | None = None) -> np.ndarray:
        """Validity mask for the whole scene as a (n_rows, n_cols) boolean array.

        This is the single definition of "surveyed pixel" for the entire
        framework. Every stage that reports a fraction of the scene divides by
        the count of this mask, so that index-based and unmixing-based coverage
        figures are computed over the identical pixel population and remain
        directly comparable.
        """
        mask = np.zeros((self.n_rows, self.n_cols), dtype=bool)
        for rsl, block in self.iter_blocks(block_rows):
            mask[rsl] = self.valid_mask(block).reshape(rsl.stop - rsl.start, self.n_cols)
        return mask


def open_cube(hdr_path: str | Path) -> EnviCube:
    """Open an ENVI BIP cube from its .hdr path (binary is the sibling file)."""
    hdr_path = Path(hdr_path)
    fields = _parse_header(hdr_path)

    n_cols = int(fields["samples"])
    n_rows = int(fields["lines"])
    n_bands = int(fields["bands"])
    dtype = _ENVI_DTYPE[int(fields["data type"])]
    interleave = fields.get("interleave", "bip").lower()
    if interleave != "bip":
        raise NotImplementedError(f"Only BIP interleave is supported, got '{interleave}'.")

    wavelengths = (_parse_float_list(fields["wavelength"])
                   if "wavelength" in fields
                   else np.arange(n_bands, dtype=float))
    pixel_size = _pixel_size_from_map_info(fields.get("map info"))

    # The binary file is the .hdr stem without the .hdr suffix (e.g. *.bip).
    binary_path = hdr_path.with_suffix("")
    if not binary_path.exists():
        # Fall back to a sibling with the recorded stem.
        candidates = list(hdr_path.parent.glob(hdr_path.stem + "*"))
        binary_path = next((c for c in candidates if c.suffix != ".hdr"), binary_path)

    # Guard against a binary that is shorter than the header declares (e.g. an
    # interrupted copy from the acquisition NAS): clamp to the whole rows that
    # actually fit, so a truncated mosaic is still processed over its valid part
    # rather than failing to map.
    row_bytes = n_cols * n_bands * np.dtype(dtype).itemsize
    file_bytes = binary_path.stat().st_size
    rows_available = file_bytes // row_bytes
    if rows_available < n_rows:
        import warnings
        warnings.warn(
            f"{binary_path.name}: file holds {rows_available} of {n_rows} "
            f"declared rows ({100 * rows_available / n_rows:.1f}%); "
            "processing the available rows only.",
            stacklevel=2,
        )
        n_rows = int(rows_available)

    memmap = np.memmap(binary_path, dtype=dtype, mode="r",
                       shape=(n_rows, n_cols, n_bands))

    return EnviCube(
        path=binary_path,
        n_rows=n_rows,
        n_cols=n_cols,
        n_bands=n_bands,
        wavelengths=wavelengths,
        pixel_size=pixel_size,
        _memmap=memmap,
    )


def as_cube(array: np.ndarray, wavelengths: np.ndarray,
            pixel_size: tuple[float, float] = (0.02, 0.02),
            name: str = "in-memory") -> EnviCube:
    """Wrap an in-memory (rows, cols, bands) array in the streaming cube API.

    Lets a sub-window of a mosaic, or a scene constructed for validation, run
    through exactly the same code path as a real cube, so experiments measure the
    pipeline rather than a reimplementation of it.
    """
    n_rows, n_cols, n_bands = array.shape
    return EnviCube(path=Path(name), n_rows=n_rows, n_cols=n_cols,
                    n_bands=n_bands, wavelengths=wavelengths,
                    pixel_size=pixel_size, _memmap=array)


def sample_valid_pixels(cube: EnviCube, max_pixels: int = 200_000,
                        block_rows: int | None = None, seed: int = 0) -> np.ndarray:
    """Reservoir-free uniform subsample of valid spectra, returned as (m, n_bands)."""
    rng = np.random.default_rng(seed)
    collected: list[np.ndarray] = []
    if block_rows is None:
        block_rows = cube.rows_per_block()
    per_block_cap = max(1, max_pixels // max(1, cube.n_rows // block_rows + 1))
    for _, block in cube.iter_blocks(block_rows):
        valid = block[cube.valid_mask(block)]
        if valid.shape[0] == 0:
            continue
        take = min(per_block_cap, valid.shape[0])
        idx = rng.choice(valid.shape[0], size=take, replace=False)
        collected.append(valid[idx])
    if not collected:
        return np.empty((0, cube.n_bands), dtype=np.float32)
    pixels = np.concatenate(collected, axis=0)
    if pixels.shape[0] > max_pixels:
        idx = rng.choice(pixels.shape[0], size=max_pixels, replace=False)
        pixels = pixels[idx]
    return pixels
