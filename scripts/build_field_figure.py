"""Compose the field-campaign montage (Fig. 2) from the deployment photographs.

Four phone photographs are letterboxed onto uniform white tiles (EXIF
orientation respected) and laid out as a 2x2 grid with a title band above each photo (no text drawn over the photographs), at
a controlled resolution so the manuscript PDF stays light.
"""

from __future__ import annotations

from pathlib import Path

from PIL import Image, ImageDraw, ImageFont, ImageOps

FIG_DIR = Path(__file__).resolve().parent.parent / "mdpi-report" / "figures"

# (file, panel label, one-line role) in reading order.
PANELS = [
    ("IMG_2267.JPEG", "a", "Beach deployment at low tide"),
    ("IMG_2349.JPEG", "b", "Pika-L payload on the M350"),
    ("IMG_1890.JPEG", "c", "RTK fix and mission control"),
    ("IMG_2329.JPEG", "d", "Intertidal reconnaissance"),
]

TILE_W, TILE_H = 1100, 790          # tile = header band + photo area
HEAD_H = 56                         # title band above the photo (never drawn over it)
PAD = 10
BG = (255, 255, 255)
INK = (40, 40, 40)


def _load_font(size: int) -> ImageFont.FreeTypeFont | ImageFont.ImageFont:
    for name in ("arialbd.ttf", "Arial_Bold.ttf", "DejaVuSans-Bold.ttf"):
        try:
            return ImageFont.truetype(name, size)
        except OSError:
            continue
    return ImageFont.load_default()


def _fit_photo(img: Image.Image, w: int, h: int) -> Image.Image:
    """Letterbox an EXIF-corrected image onto a white area of w x h."""
    img = ImageOps.exif_transpose(img).convert("RGB")
    area = Image.new("RGB", (w, h), BG)
    inner = ImageOps.contain(img, (w - 2 * PAD, h - 2 * PAD))
    area.paste(inner, ((w - inner.width) // 2, (h - inner.height) // 2))
    return area


def main() -> None:
    cap_font = _load_font(34)

    tiles = []
    for fname, label, role in PANELS:
        tile = Image.new("RGB", (TILE_W, TILE_H), BG)
        tile.paste(_fit_photo(Image.open(FIG_DIR / fname), TILE_W, TILE_H - HEAD_H), (0, HEAD_H))
        draw = ImageDraw.Draw(tile)
        text = f"({label}) {role}"
        tw = draw.textlength(text, font=cap_font)
        draw.text(((TILE_W - tw) / 2, 10), text, fill=INK, font=cap_font)
        tiles.append(tile)

    grid = Image.new("RGB", (2 * TILE_W + PAD, 2 * TILE_H + PAD), BG)
    positions = [(0, 0), (TILE_W + PAD, 0), (0, TILE_H + PAD),
                 (TILE_W + PAD, TILE_H + PAD)]
    for tile, pos in zip(tiles, positions):
        grid.paste(tile, pos)

    out = FIG_DIR / "fig_field_campaign.png"
    grid.save(out, optimize=True)
    print(f"[field] wrote {out} ({grid.width}x{grid.height})")


if __name__ == "__main__":
    main()
