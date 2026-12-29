"""Optional first step to recover five-cluster assignments from the original LSI PDFs."""

import argparse
import csv
from pathlib import Path

import pymupdf


OUT = Path(__file__).resolve().parent / "results"
FILES = {
    "B10": ("LSI_SALL2KO_5clusters.pdf", 11669),
    "B11": ("LSI_WT_5clusters.pdf", 10433),
}


def recover(path, sample, expected):
    with pymupdf.open(path) as pdf:
        if len(pdf) != 1:
            raise ValueError(f"Expected a single-page vector plot in {path}")
        page = pdf[0]
        shapes = [
            d for d in page.get_drawings()
            if d["type"] == "fs" and len(d["items"]) == 4
        ]
    # The five keys in each original DimPlot are labeled 0 through 4
    # from top to bottom. The smaller circles are data points in draw order.
    keys = sorted((d for d in shapes if 7 < d["rect"].width < 8),
                  key=lambda d: d["rect"].y0)
    colors = {d["fill"]: k for k, d in enumerate(keys)}
    dots = [d for d in shapes if 1.1 < d["rect"].width < 1.2]
    if len(keys) != 5 or len(colors) != 5 or len(dots) != expected:
        raise ValueError(f"Unexpected point or key count in {path}")
    if set(d["fill"] for d in dots) != set(colors):
        raise ValueError(f"Points and keys differ in {path}")
    with (OUT / f"{sample}_points.tsv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream, delimiter="\t")
        writer.writerow(["x", "y", "cluster"])
        for dot in dots:
            rect = dot["rect"]
            writer.writerow([(rect.x0 + rect.x1) / 2, (rect.y0 + rect.y1) / 2, colors[dot["fill"]]])
    print(sample, len(dots), "points. Validate against the LSI coordinates with 00_prepare_inputs.R.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pdf_directory", type=Path)
    args = parser.parse_args()
    OUT.mkdir(exist_ok=True)
    for sample, (name, count) in FILES.items():
        recover(args.pdf_directory / name, sample, count)
