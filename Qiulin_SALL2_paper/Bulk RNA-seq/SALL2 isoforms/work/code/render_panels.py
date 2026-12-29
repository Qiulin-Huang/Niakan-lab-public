"""Export 600-dpi PNG and vector SVG files from the panel PDF."""

import sys, os
from pathlib import Path

R = Path(__file__).resolve().parents[1]
OUT = Path(os.environ.get("S3_RESULTS", R.parent / "Results")).resolve()

import pymupdf as fitz


def render(nm):
    path = OUT / (nm + ".pdf")
    d = fitz.open(path)
    assert len(d) == 1
    p = d[0]
    t = p.get_text()
    assert (
        "E11" in t and "SALL2-206" in t and "21,537,300" in t and "21,521,000" in t and "B11" in t
    )
    assert len(p.get_images()) == 0
    assert all(row[2] == "TrueType" and len(d.extract_font(row[0])[3]) > 0 for row in p.get_fonts())
    folder = OUT / "Figure files"
    folder.mkdir(exist_ok=True)
    px = p.get_pixmap(dpi=600)
    px.save(folder / (nm + " - 600 dpi.png"))
    (folder / (nm + ".svg")).write_text(p.get_svg_image(text_as_path=1), encoding="utf-8")
    assert px.width >= 4370 and px.height > 2200
    d2 = fitz.open(folder / (nm + ".svg"))
    assert len(d2) == 1
    d2[0].get_pixmap(matrix=fitz.Matrix(1.25, 1.25))
    d2.close()
    print(nm, "all fonts embedded", px.width, px.height)
    (R / "proof").mkdir(exist_ok=True)
    p.get_pixmap(matrix=fitz.Matrix(2.7, 2.7)).save(R / "proof" / ("plot_" + "B11" + ".png"))
    d.close()


if __name__ == "__main__":
    for nm in sys.argv[1:] or ["Figure S3B-D - E11 and B11"]:
        render(nm)
