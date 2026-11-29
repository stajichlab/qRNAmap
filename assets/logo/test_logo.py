#!/usr/bin/env python3
# /// script
# requires-python = ">=3.10"
# dependencies = ["fonttools", "resvg-py", "pillow"]
# ///
"""Tests for the logo build.  Run: uv run assets/logo/test_logo.py"""
import io
import re
import sys
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import build_logo  # noqa: E402

HERE = build_logo.HERE
SVGS = build_logo.build_all()


class LogoTests(unittest.TestCase):
    def test_well_formed_and_self_contained(self):
        for name, svg in SVGS.items():
            root = ET.fromstring(svg)  # raises if malformed
            self.assertTrue(root.tag.endswith("svg"), name)
            self.assertNotIn("<text", svg, f"{name}: text must be outlined")
            self.assertNotIn("http://www.w3.org/1999/xlink", svg, name)
            self.assertNotRegex(svg, r'(href|src)="(?!#)', f"{name}: external ref")

    def test_ids_unique_per_file_and_across_lockups(self):
        for name, svg in SVGS.items():
            ids = re.findall(r' id="([^"]+)"', svg)
            self.assertEqual(len(ids), len(set(ids)), name)

    def test_icons_are_square_256(self):
        for name in ("qrnamap-icon.svg", "qrnamap-favicon.svg"):
            self.assertIn('viewBox="0 0 256 256"', SVGS[name])

    def test_committed_files_are_current(self):
        for name, svg in SVGS.items():
            self.assertEqual((HERE / name).read_text(), svg,
                             f"{name} is stale: run assets/logo/build_logo.py")

    def test_renders_nonblank_at_favicon_sizes(self):
        try:
            import resvg_py
            from PIL import Image
        except ImportError:
            self.skipTest("resvg-py/pillow not installed")
        for name in ("qrnamap-icon.svg", "qrnamap-favicon.svg"):
            for w in (16, 32):
                data = resvg_py.svg_to_bytes(svg_string=SVGS[name], width=w)
                im = Image.open(io.BytesIO(bytes(data))).convert("RGBA")
                self.assertEqual(im.size, (w, w))
                colours = {p[:3] for p in im.getdata() if p[3] > 200}
                self.assertGreaterEqual(len(colours), 3, f"{name}@{w}")  # navy, teal, orange

    def test_exports_sizes_and_ico(self):
        from PIL import Image

        ex = build_logo.export_all(SVGS)
        for w in build_logo.ICON_PNG_SIZES:
            self.assertEqual(ex[f"qrnamap-icon-{w}.png"].size, (w, w))
        for w in build_logo.FAVICON_PNG_SIZES:
            self.assertEqual(ex[f"qrnamap-favicon-{w}.png"].size, (w, w))
        apple = ex["apple-touch-icon.png"]
        self.assertEqual((apple.size, apple.mode), ((180, 180), "RGB"))
        self.assertEqual(apple.getpixel((0, 0)), (0x12, 0x26, 0x3A))  # opaque corner
        self.assertEqual(ex["qrnamap-social-preview.png"].size, (1280, 640))
        ico = Image.open(io.BytesIO(ex["favicon.ico"]))
        self.assertEqual(ico.format, "ICO")
        self.assertEqual(set(ico.info["sizes"]), {(s, s) for s in build_logo.ICO_SIZES})
        for name in build_logo.LOCKUP_PNG_WIDTHS:
            self.assertEqual(ex[f"{name}.png"].size[0], build_logo.LOCKUP_PNG_WIDTHS[name])

    def test_committed_exports_present(self):
        names = [f"qrnamap-icon-{w}.png" for w in build_logo.ICON_PNG_SIZES]
        names += ["favicon.ico", "apple-touch-icon.png"]
        for n in names:
            self.assertTrue((HERE / "export" / n).is_file(), n)

    def test_wordmark_dark_and_light_differ(self):
        self.assertNotEqual(SVGS["qrnamap-wordmark.svg"], SVGS["qrnamap-wordmark-dark.svg"])


if __name__ == "__main__":
    unittest.main()
