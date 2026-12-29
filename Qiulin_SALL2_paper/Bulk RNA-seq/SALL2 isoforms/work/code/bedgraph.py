"""Write lossless zero-based half-open bedGraph intervals and confirm round trip."""

from pathlib import Path
import csv, itertools, os

R = Path(__file__).resolve().parents[1]
OUT = Path(os.environ.get("S3_RESULTS", R.parent / "Results")).resolve()
folder = OUT / "Source data" / "Genome browser"
folder.mkdir(exist_ok=True)
with (OUT / "Source data" / "S3D per-base depth.tsv").open(encoding="utf-8-sig") as h:
    rows = list(csv.DictReader(h, delimiter="\t"))
assert all(
    r["chrom"] == "chr14" and int(r["position_1based"]) == 21521000 + i for i, r in enumerate(rows)
)
for col, file in [("E11", "E11_SRR37676545_pairs"), ("B11", "B11_SRR37676589_pairs")]:
    values = [int(r[col]) for r in rows]
    pos = 21521000 - 1
    dst = folder / (file + ".bedGraph")
    with dst.open("w", newline="") as f:
        for n, g in itertools.groupby(values):
            width = sum(1 for x in g)
            f.write(f"chr14\t{pos}\t{pos + width}\t{n}\n")
            pos += width
    assert pos == 21537300
    check = []
    pos = 21521000 - 1
    with dst.open() as h:
        for line in h:
            ch, x, y, v = line.rstrip().split("\t")
            assert ch == "chr14" and int(x) == pos
            check.extend([int(v)] * (int(y) - int(x)))
            pos = int(y)
    assert check == values
    print(file, len(values), sum(values), max(values), flush=True)
with (folder / "README.txt").open("w", encoding="utf-8") as f:
    f.write(
        "GRCh38  |  chr14:21,521,000-21,537,300\n\nLoad the bedGraph files as separate tracks. Intervals use a zero-based start and an exclusive end. The plotted region is shown in the direction of SALL2 transcription, from higher to lower coordinates. A conventional genome browser usually shows the reverse order.\n\nE11 and B11 are raw exact-pair depths. Each pair contributes at most once per base. These tracks do not represent every RNA-seq alignment.\n"
    )
