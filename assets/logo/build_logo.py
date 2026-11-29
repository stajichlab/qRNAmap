#!/usr/bin/env python3
# /// script
# requires-python = ">=3.10"
# dependencies = ["fonttools", "resvg-py", "pillow"]
# ///
"""Generate the qRNAmap logo SVGs (icon, favicon, wordmark, lockups).

Run:  uv run assets/logo/build_logo.py          (writes SVGs, then PNG/ICO to export/)

Design: a map pin whose tip sits on the crest of an RNA-like wave, on a navy
tile.  The wordmark is Inter Bold (SIL OFL, see fonts/Inter-OFL.txt) converted
to outlined paths, so the SVGs need no installed font and contain no <text>.
"""
from __future__ import annotations

import io
import sys
from pathlib import Path

from fontTools.pens.boundsPen import BoundsPen
from fontTools.pens.svgPathPen import SVGPathPen
from fontTools.pens.transformPen import TransformPen
from fontTools.ttLib import TTFont

HERE = Path(__file__).resolve().parent
FONT = HERE / "fonts" / "Inter-Bold.woff"

NAVY = "#12263A"
TEAL = "#2BB3A8"
ORANGE = "#F28C28"
# Wordmark colours, chosen for contrast on a light / dark page background.
INK_LIGHT, RNA_LIGHT = NAVY, "#0B7A74"
INK_DARK, RNA_DARK = "#F2F6F8", TEAL

K = 0.3642  # cubic-bezier control ratio that approximates a sine half-wave


def wave_path(xs: list[float], peak_y: float, trough_y: float) -> str:
    """Smooth wave through alternating peak/trough points at the given x's.

    xs[i] is a peak for even i, a trough for odd i.
    """
    pts = [(x, peak_y if i % 2 == 0 else trough_y) for i, x in enumerate(xs)]
    d = f"M{pts[0][0]:g} {pts[0][1]:g}"
    for (x0, y0), (x1, y1) in zip(pts, pts[1:]):
        w = (x1 - x0) * K
        d += f" C{x0 + w:g} {y0:g} {x1 - w:g} {y1:g} {x1:g} {y1:g}"
    return d


def pin_path(cx: float, tip_y: float, r: float) -> tuple[str, float]:
    """Map-pin outline with its tip at (cx, tip_y); returns (path, head_cy)."""
    cy = tip_y - 1.52 * r
    d = (
        f"M{cx:g} {tip_y:g} C{cx:g} {tip_y:g} {cx - r:g} {cy + 0.68 * r:g} {cx - r:g} {cy:g} "
        f"A{r:g} {r:g} 0 0 1 {cx + r:g} {cy:g} "
        f"C{cx + r:g} {cy + 0.68 * r:g} {cx:g} {tip_y:g} {cx:g} {tip_y:g}Z"
    )
    return d, cy


def icon_body(uid: str, *, amp: float, half: float, stroke: float, r: float,
              hole: float, mid_y: float, xs: list[float], rim: bool = False) -> str:
    """Tile + wave + pin, in a 256x256 box.  `uid` keeps clip ids unique."""
    peak, trough = mid_y - amp, mid_y + amp
    pin, cy = pin_path(128, peak, r)
    return (
        f'<clipPath id="{uid}-tile"><rect width="256" height="256" rx="48"/></clipPath>'
        f'<g clip-path="url(#{uid}-tile)">'
        f'<rect width="256" height="256" fill="{NAVY}"/>'
        f'<path d="{wave_path(xs, peak, trough)}" fill="none" stroke="{TEAL}" '
        f'stroke-width="{stroke:g}" stroke-linecap="round" stroke-linejoin="round"/>'
        # navy outline separates the pin from the wave where they meet
        f'<path d="{pin}" fill="{ORANGE}" stroke="{NAVY}" stroke-width="12" '
        f'stroke-linejoin="round" paint-order="stroke"/>'
        f'<circle cx="128" cy="{cy:g}" r="{hole:g}" fill="{NAVY}"/>'
        f"</g>"
        + (f'<rect x="1.5" y="1.5" width="253" height="253" rx="46.5" fill="none" '
           f'stroke="{TEAL}" stroke-opacity=".45" stroke-width="3"/>' if rim else "")
    )


def icon_svg(uid="qi") -> str:
    body = icon_body(uid, amp=26, half=52, stroke=18, r=50, hole=18, mid_y=188,
                     xs=[24, 76, 128, 180, 232])
    return _svg("0 0 256 256", "qRNAmap icon", body)


def favicon_svg(uid="qf") -> str:
    """Bolder, simpler variant that stays legible at 16-32 px."""
    body = icon_body(uid, amp=26, half=72, stroke=22, r=62, hole=23, mid_y=198,
                     xs=[-16, 56, 128, 200, 272])
    return _svg("0 0 256 256", "qRNAmap favicon", body)


def _svg(viewbox: str, title: str, body: str) -> str:
    return (
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="{viewbox}" role="img" '
        f'aria-label="{title}"><title>{title}</title>{body}</svg>\n'
    )


# ---------------------------------------------------------------- wordmark

# Manual pair adjustments (in em) since GPOS kerning is not applied.
KERN = {("R", "N"): 0.0, ("N", "A"): -0.012, ("A", "m"): -0.012}
TRACK = -0.012  # global letter-spacing, em


def wordmark(size: float, ink: str, rna: str) -> tuple[str, float, float, float]:
    """Outlined 'qRNAmap'.  Returns (svg group, width, cap_height, descender).

    Baseline is y=0, glyphs grow upward (negative y).
    """
    font = TTFont(FONT)
    gs, cmap, hmtx = font.getGlyphSet(), font.getBestCmap(), font["hmtx"]
    s = size / font["head"].unitsPerEm
    text = "qRNAmap"
    colours = {"q": ink, "m": ink, "a": ink, "p": ink, "R": rna, "N": rna, "A": rna}
    x, parts, ymin = 0.0, [], 0.0
    for i, ch in enumerate(text):
        g = cmap[ord(ch)]
        pen = SVGPathPen(gs, ntos=lambda v: f"{v:.2f}".rstrip("0").rstrip("."))
        gs[g].draw(TransformPen(pen, (s, 0, 0, -s, x, 0)))
        bp = BoundsPen(gs)
        gs[g].draw(bp)
        if bp.bounds:
            ymin = min(ymin, bp.bounds[1] * s)
        parts.append(f'<path d="{pen.getCommands()}" fill="{colours[ch]}"/>')
        x += hmtx[g][0] * s + TRACK * size
        if i + 1 < len(text):
            x += KERN.get((ch, text[i + 1]), 0) * size
    cap = font["OS/2"].sCapHeight * s
    return "<g>" + "".join(parts) + "</g>", x - TRACK * size, cap, -ymin


def wordmark_svg(dark: bool) -> str:
    ink, rna = (INK_DARK, RNA_DARK) if dark else (INK_LIGHT, RNA_LIGHT)
    g, w, cap, desc = wordmark(100, ink, rna)
    pad = 4
    vb = f"{-pad:g} {-cap - pad:g} {w + 2 * pad:g} {cap + desc + 2 * pad:g}"
    return _svg(vb, "qRNAmap", g)


def horizontal_svg(dark: bool) -> str:
    ink, rna = (INK_DARK, RNA_DARK) if dark else (INK_LIGHT, RNA_LIGHT)
    size = 118
    g, w, cap, desc = wordmark(size, ink, rna)
    gap = 44
    base = 128 + cap / 2  # vertically centre the capitals on the icon
    body = (
        icon_body("qh" + ("d" if dark else "l"), amp=26, half=52, stroke=18, r=50,
                  hole=18, mid_y=188, xs=[24, 76, 128, 180, 232], rim=dark)
        + f'<g transform="translate({256 + gap:g} {base:g})">{g}</g>'
    )
    total = 256 + gap + w
    return _svg(f"0 0 {total:g} 256", "qRNAmap", body)


def stacked_svg(dark: bool) -> str:
    ink, rna = (INK_DARK, RNA_DARK) if dark else (INK_LIGHT, RNA_LIGHT)
    size = 112
    g, w, cap, desc = wordmark(size, ink, rna)
    width = max(256.0, w)
    gap = 36
    base = 256 + gap + cap
    body = (
        f'<g transform="translate({(width - 256) / 2:g} 0)">'
        + icon_body("qs" + ("d" if dark else "l"), amp=26, half=52, stroke=18, r=50,
                    hole=18, mid_y=188, xs=[24, 76, 128, 180, 232], rim=dark)
        + "</g>"
        + f'<g transform="translate({(width - w) / 2:g} {base:g})">{g}</g>'
    )
    return _svg(f"0 0 {width:g} {base + desc:g}", "qRNAmap", body)


def social_svg() -> str:
    """1280x640 GitHub social-preview card: the horizontal logo centred on a light ground."""
    import re

    inner = horizontal_svg(False)
    vb, body = re.search(r'viewBox="([^"]+)".*?</title>(.*)</svg>', inner, re.S).groups()
    lw, lh = (float(v) for v in vb.split()[2:])
    w = 900.0
    h = w * lh / lw
    nested = (f'<svg x="{(1280 - w) / 2:g}" y="{(640 - h) / 2:g}" width="{w:g}" height="{h:g}" '
              f'viewBox="{vb}">{body}</svg>')
    return _svg("0 0 1280 640", "qRNAmap",
                f'<rect width="1280" height="640" fill="#F2F6F8"/>{nested}')


def build_all() -> dict[str, str]:
    return {
        "qrnamap-icon.svg": icon_svg(),
        "qrnamap-favicon.svg": favicon_svg(),
        "qrnamap-wordmark.svg": wordmark_svg(False),
        "qrnamap-wordmark-dark.svg": wordmark_svg(True),
        "qrnamap-logo-horizontal.svg": horizontal_svg(False),
        "qrnamap-logo-horizontal-dark.svg": horizontal_svg(True),
        "qrnamap-logo-stacked.svg": stacked_svg(False),
        "qrnamap-logo-stacked-dark.svg": stacked_svg(True),
        "qrnamap-social-preview.svg": social_svg(),
    }


# ---------------------------------------------------------------- exports

ICON_PNG_SIZES = (64, 128, 192, 256, 512, 1024)   # from the full icon
FAVICON_PNG_SIZES = (16, 32, 48)                  # from the bold favicon
ICO_SIZES = (16, 32, 48)
APPLE_TOUCH = 180  # opaque full-bleed square: iOS applies its own corner mask
LOCKUP_PNG_WIDTHS = {
    "qrnamap-logo-horizontal": 1200, "qrnamap-logo-horizontal-dark": 1200,
    "qrnamap-logo-stacked": 800, "qrnamap-logo-stacked-dark": 800,
}


def _render(svg: str, width: int):
    import resvg_py
    from PIL import Image

    data = resvg_py.svg_to_bytes(svg_string=svg, width=width)
    return Image.open(io.BytesIO(bytes(data))).convert("RGBA")


def export_all(svgs: dict[str, str]) -> dict[str, object]:
    """Rasterise the SVGs.  Returns {relative filename: PIL image or ico bytes}."""
    from PIL import Image

    out: dict[str, object] = {}
    for w in ICON_PNG_SIZES:
        out[f"qrnamap-icon-{w}.png"] = _render(svgs["qrnamap-icon.svg"], w)
    for w in FAVICON_PNG_SIZES:
        out[f"qrnamap-favicon-{w}.png"] = _render(svgs["qrnamap-favicon.svg"], w)
    # Opaque square for iOS: draw the tile over navy so corners are not transparent.
    tile = _render(svgs["qrnamap-icon.svg"], APPLE_TOUCH)
    flat = Image.new("RGBA", tile.size, NAVY)
    flat.alpha_composite(tile)
    out["apple-touch-icon.png"] = flat.convert("RGB")
    for name, w in LOCKUP_PNG_WIDTHS.items():
        out[f"{name}.png"] = _render(svgs[f"{name}.svg"], w)
    out["qrnamap-social-preview.png"] = _render(svgs["qrnamap-social-preview.svg"], 1280).convert("RGB")
    # Multi-size .ico from the bold favicon (PIL downsizes from the largest frame).
    big = _render(svgs["qrnamap-favicon.svg"], 256)
    buf = io.BytesIO()
    big.save(buf, format="ICO", sizes=[(s, s) for s in ICO_SIZES])
    out["favicon.ico"] = buf.getvalue()
    return out


def write_exports(svgs: dict[str, str], out: Path) -> None:
    out.mkdir(parents=True, exist_ok=True)
    for name, obj in export_all(svgs).items():
        if isinstance(obj, bytes):
            (out / name).write_bytes(obj)
        else:
            obj.save(out / name, optimize=True)
        print("wrote", out / name)


if __name__ == "__main__":
    out = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE
    out.mkdir(parents=True, exist_ok=True)
    svgs = build_all()
    for name, svg in svgs.items():
        (out / name).write_text(svg)
        print("wrote", out / name)
    write_exports(svgs, out / "export")
