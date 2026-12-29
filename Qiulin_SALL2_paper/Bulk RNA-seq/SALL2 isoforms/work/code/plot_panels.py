"""Draw the publication panels from the source TSVs. No resampling or smoothing.
Uses Arial when available, otherwise ReportLab Vera.
Set S3_RESULTS to a directory containing 'Source data' to redraw independently.
"""

from pathlib import Path
import os, csv
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.units import mm
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont

ROOT = Path(__file__).resolve().parents[1]
OUT = Path(os.environ.get("S3_RESULTS", ROOT.parent / "Results")).resolve()
DATA = OUT / "Source data"


def tsv(name):
    with (DATA / name).open(encoding="utf-8-sig", newline="") as h:
        return list(csv.DictReader(h, delimiter="\t"))


fonts = Path(os.getenv("ARIAL_DIR", "C:/Windows/Fonts"))
font_files = (("A", "arial.ttf"), ("B", "arialbd.ttf"), ("I", "ariali.ttf"))
use_vera = not all((fonts / f).is_file() for _, f in font_files)
if use_vera:
    import reportlab

    fonts = Path(reportlab.__file__).resolve().parent / "fonts"
    font_files = (("A", "Vera.ttf"), ("B", "VeraBd.ttf"), ("I", "VeraIt.ttf"))
for face, file in font_files:
    pdfmetrics.registerFont(TTFont(face, str(fonts / file)))
W = 185 * mm
H = W * 1170 / 2239
ink = "#1B1B1B"
grey = "#455257"
grid = "#D6DCDD"
band = "#F3F6F7"
colors = ("#1B6EA5", "#C95C2B")
inkcolors = ("#155981", "#AC451A")
fills = ("#70A0BF", "#DE9677")
order = ("202", "207", "205", "206", "201", "204", "203")
names = (
    "E1A, long",
    "E1, long",
    "short E1A",
    "E1-related short ORF",
    "E1A-related splice form",
    "E1-related splice form",
    "alternative E1 splice",
)
all_c = tsv("S3C junctions.tsv")
jx = {(r["sample"], r["junction"]): r for r in all_c}
meta = {r["sample"]: r for r in tsv("Libraries.tsv")}
positions = tsv("S3D per-base depth.tsv")
assert [int(r["position_1based"]) for r in positions] == list(range(21521000, 21537301))
assert all(r["chrom"] == "chr14" for r in positions)


def num(v):
    if v > 0 and v < 0.01:
        return "<0.01"
    return ("%.2f" % v).rstrip("0").rstrip(".")


def redraw():
    control = "B11"
    pair = ("E11", control)
    tx = {
        (r["sample"], r["transcript_name"][-3:]): r
        for r in tsv("S3B transcript abundance.tsv")
        if r["sample"] in pair and r["panel_B"] == "yes"
    }
    assert len(tx) == 14
    assert {tx[s, t]["run"] for s in pair for t in order} == {meta[s]["SRA_run"] for s in pair}
    for t in order:
        assert tx["E11", t]["transcript_id"] == tx[control, t]["transcript_id"]
    checked = tsv("S3C SRA cross-check.tsv")
    for s in pair:
        for i in range(1, 7):
            event = f"J{i}"
            spots = {
                r["spot"]
                for r in checked
                if r["sample"] == s
                and r["junction"] == event
                and r["sequence_and_quality_confirmed_directly_in_SRA"] == "yes"
            }
            assert jx[s, event]["run"] == meta[s]["SRA_run"]
            assert int(jx[s, event]["panel_C_count"]) == len(spots)
    depth = {s: [int(r[s]) for r in positions[::-1]] for s in pair}
    assert all(max(depth[s]) == int(meta[s]["panel_D_peak"]) for s in pair)
    description = "E11 and B11"
    path = OUT / f"Figure S3B-D - {description}.pdf"
    c = Canvas(str(path), pagesize=(W, H), invariant=1, initialFontName="A")
    c.setAuthor("SALL2 analysis")
    c.setTitle(f"Figure S3B–D. SALL2 transcript analysis in {description}")

    def text(x, y, msg, size=6.25, face="A", color=ink, align="left", angle=0):
        c.saveState()
        c.translate(x, H - y)
        c.rotate(angle)
        c.setFont(face, size)
        c.setFillColor(HexColor(color))
        width = pdfmetrics.stringWidth(str(msg), face, size)
        dx = {"left": 0, "right": -width, "center": -width / 2}[align]
        if not angle:
            assert x + dx >= -0.01 and x + dx + width <= W + 0.01 and y + size * 0.2 <= H, (
                msg,
                x + dx,
                x + dx + width,
                y,
            )
        c.drawString(dx, 0, str(msg))
        c.restoreState()
        return width

    def line(x1, y1, x2, y2, col=ink, weight=0.6):
        c.setLineWidth(weight)
        c.setStrokeColor(HexColor(col))
        c.line(x1, H - y1, x2, H - y2)

    def dot(x, y, r, col, hollow=False):
        c.setFillColor(HexColor("#FFFFFF" if hollow else col))
        c.setStrokeColor(HexColor(col))
        c.setLineWidth(0.82 if hollow else 0.1)
        c.circle(x, H - y, r - (0.38 if hollow else 0), fill=1, stroke=int(hollow))

    def group(l, r, n, ticks, limit, label):
        top, bottom = 27.5, 139.5
        ht = (bottom - top) / n
        xf = lambda v: l + (r - l) * v / limit
        for i in range(0, n, 2):
            c.setFillColor(HexColor(band))
            c.rect(l, H - top - (i + 1) * ht, r - l, ht, fill=1, stroke=0)
        for t in ticks:
            x = xf(t)
            line(x, top, x, bottom, grid, 0.39)
            line(x, bottom, x, bottom + 1.95)
            text(x, bottom + 8.1, "%g" % t, 6.4, align="center")
        line(l, top, r, top, grid, 0.28)
        line(r, top, r, bottom, grid, 0.28)
        line(l, bottom, r, bottom)
        text((l + r) / 2, bottom + 16.5, label, 6.4, align="center")
        return xf, [top + (i + 0.5) * ht for i in range(n)]

    def geno(x, y, j, label, gt):
        dot(x, y - 2.1, 1.82, colors[j])
        x += 3.6
        x += text(x, y, label + " (", 6.45)
        x += text(x, y, "SALL2", 6.45, "I")
        x += text(x, y - 2.3, gt, 5.08)
        return x + text(x, y, ")", 6.45)

    text(4.5, 16.5, "B", 14.2, "B")
    text(25, 11.8, "Transcript abundance", 8.15 if use_vera else 8.85, "B")
    last = geno(135, 12, 0, "E11", "−/−")
    last = geno(last + 10, 12, 1, "B11", "+/+")
    assert last < 254
    text(25, 21.15, "Day 10 in E8, one paired-end library per clone", 6.25, color=grey)
    text(266.6, 16.5, "C", 14.2, "B")
    text(290, 11.8, "Direct junction-supporting fragments", 8.85, "B")
    text(
        290,
        21.15,
        "Exact 41-nt match with ≥15 nt per flank and Phred ≥20 at every base",
        6.16,
        color=grey,
    )
    peak = max(float(v["TPM"]) for v in tx.values())
    step = next(
        s
        for s in (
            0.2,
            0.5,
            1,
            2,
            3,
            4,
            5,
            6,
            8,
            10,
            12,
            15,
            20,
            25,
            30,
            40,
            50,
            60,
            80,
            100,
            150,
            200,
            300,
            400,
            500,
        )
        if 5 * s >= 1.13 * peak
    )
    lim = step * 5
    lx, rx = 106.2, 248.2
    widest = max(
        pdfmetrics.stringWidth(f"SALL2-{t} | {label}", "A", 1) for t, label in zip(order, names)
    )
    label_size = min(6.03, (lx - 6) / widest)
    xf, ys = group(lx, rx, 7, [step * k for k in range(6)], lim, "TPM (linear scale)")
    for i, t in enumerate(order):
        y = ys[i]
        for yy, label in [
            (y - 1.45, "SALL2-" + t + " | " + names[i]),
            (y + 5.05, tx["E11", t]["transcript_id"]),
        ]:
            text(lx - 3.5, yy, label, label_size, align="right")
        for j, s in enumerate(pair):
            v = float(tx[s, t]["TPM"])
            xx = xf(v)
            yy = y + (-3.35, 3.35)[j]
            dot(xx, yy, 1.78, colors[j], v == 0)
            if v > 0:
                val = num(v)
                wid = pdfmetrics.stringWidth(val, "A", 5.85)
                side = 1 if xx + wid + 4 < rx - 0.3 else -1
                text(
                    xx + side * 3.45,
                    yy + 2.05,
                    val,
                    5.85,
                    "A",
                    inkcolors[j],
                    "left" if side == 1 else "right",
                )
    lx, rx = 370, 518.1
    xf, ys = group(lx, rx, 6, range(0, 21, 4), 20, "Read pairs with a qualifying junction marker")
    for i, y in enumerate(ys, 1):
        key = "J" + str(i)
        z = jx["E11", key]
        assert (
            z["compatible_GENCODE_SALL2_models"]
            == jx[control, key]["compatible_GENCODE_SALL2_models"]
        )
        for yy, label in [
            (y - 1.65, key + "  " + z["event"]),
            (y + 5.4, "GENCODE " + z["compatible_GENCODE_SALL2_models"]),
        ]:
            font_size = min(6.22, (lx - 258) / pdfmetrics.stringWidth(label, "A", 1))
            width = text(lx - 4, yy, label, font_size, align="right")
            assert lx - 4 - width > 253
        for j, s in enumerate(pair):
            v = int(jx[s, key]["panel_C_count"])
            x = xf(v)
            yy = y + (-3.55, 3.55)[j]
            if v:
                line(lx, yy, x, yy, fills[j], 3.0)
            dot(x, yy, 1.78, colors[j], v == 0)
            if v:
                text(x + 3.55, yy + 2.1, v, 6.18, "B", inkcolors[j])
    # Every position is shown. A step is drawn at every change of depth.
    text(4.5, 176.8, "D", 14.2, "B")
    text(25, 172.4, "SALL2 fragment depth", 8.85, "B")
    text(
        518.1,
        172.0,
        "GRCh38, chr14   |   Direction of transcription " + ("->" if use_vera else "→"),
        6.42,
        color=grey,
        align="right",
    )
    left, right = 56, 505

    def xp(idx):
        return left + (right - left) * idx / 16301

    for pos, label in [(21536996, "E1"), (21526195, "E1A"), (21523569, "Shared downstream region")]:
        text(xp(21537300 - pos), 182.7, label, 6.52, "B", "#4D5A5D", "center")
    for j, s in enumerate(pair):
        zero = (218.7, 260.0)[j]
        height = 32.5
        limit = 44
        ticks = (0, 20, 40)

        def yp(v):
            return H - zero + height * v / limit

        assert max(depth[s]) <= limit
        for v in ticks[1:]:
            line(left, H - yp(v), right, H - yp(v), grid, 0.33)
        p = c.beginPath()
        p.moveTo(left, yp(0))
        prev = 0
        for k, v in enumerate(depth[s]):
            if v != prev:
                p.lineTo(xp(k), yp(prev))
                p.lineTo(xp(k), yp(v))
                prev = v
        p.lineTo(right, yp(prev))
        p.lineTo(right, yp(0))
        p.close()
        c.setFillColor(HexColor(fills[j]))
        c.setStrokeColor(HexColor(colors[j]))
        c.setLineJoin(1)
        c.setLineWidth(0.46)
        c.drawPath(p, fill=1, stroke=1)
        for v in ticks:
            line(left - 2.2, H - yp(v), left, H - yp(v))
            text(left - 4.45, H - yp(v) + 2.1, v, 6.12, align="right")
        line(left, zero - height, left, zero)
        line(left, zero, right, zero)
        text(21.2, zero - height / 2 - 0.45, s, 7.35, "B", inkcolors[j], "center")
        text(21.2, zero - height / 2 + 7.15, "pairs", 6.15, "A", inkcolors[j], "center")
    for pos in (21537300, 21534000, 21531000, 21528000, 21525000, 21521000):
        x = xp(21537300 - pos)
        line(x, 260, x, 262)
        text(x, 269.55, f"{pos:,}", 6.1, align="center")
    c.showPage()
    c.save()
    print(path.name, peak, lim)
    return path


if __name__ == "__main__":
    redraw()
