"""Compose the field-campaign montage (Fig. 2) from the deployment photographs.

Four phone photographs are letterboxed onto uniform white tiles (EXIF
orientation respected) and laid out as a 2x2 grid with corner panel labels, at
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

TILE_W, TILE_H = 1100, 750          # landscape tile (4:3-ish)
PAD = 10
BG = (255, 255, 255)


def _load_font(size: int) -> ImageFont.FreeTypeFont | ImageFont.ImageFont:
    for name in ("arialbd.ttf", "Arial_Bold.ttf", "DejaVuSans-Bold.ttf"):
        try:
            return ImageFont.truetype(name, size)
        except OSError:
            continue
    return ImageFont.load_default()


def _fit_tile(img: Image.Image) -> Image.Image:
    """Letterbox an EXIF-corrected image onto a uniform white tile."""
    img = ImageOps.exif_transpose(img).convert("RGB")
    tile = Image.new("RGB", (TILE_W, TILE_H), BG)
    inner = ImageOps.contain(img, (TILE_W - 2 * PAD, TILE_H - 2 * PAD))
    tile.paste(inner, ((TILE_W - inner.width) // 2, (TILE_H - inner.height) // 2))
    return tile


def main() -> None:
    label_font = _load_font(46)
    cap_font = _load_font(30)

    tiles = []
    for fname, label, role in PANELS:
        tile = _fit_tile(Image.open(FIG_DIR / fname))
        draw = ImageDraw.Draw(tile)
        # Panel label on a dark chip, top-left.
        draw.rectangle([8, 8, 66, 66], fill=(20, 40, 90))
        draw.text((22, 12), label, fill=(255, 255, 255), font=label_font)
        # Role caption on a translucent strip, bottom.
        strip_h = 44
        strip = Image.new("RGBA", (TILE_W, strip_h), (20, 40, 90, 200))
        tile.paste(strip, (0, TILE_H - strip_h), strip)
        draw.text((16, TILE_H - strip_h + 8), f"({label}) {role}",
                  fill=(255, 255, 255), font=cap_font)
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
