"""Fetch library records from ENA and pin the GENCODE human reference inputs."""

import csv
import io
import json
from pathlib import Path
import time
from urllib.parse import urlencode
from urllib.request import Request, urlopen

FOLDER = Path(__file__).resolve().parents[1] / "metadata"
FIELDS = [
    "run_accession",
    "sample_accession",
    "secondary_sample_accession",
    "experiment_accession",
    "study_accession",
    "experiment_title",
    "library_layout",
    "library_strategy",
    "library_source",
    "library_selection",
    "instrument_model",
    "read_count",
    "base_count",
]
REFERENCES = [
    {
        "file": "gencode.v50.transcripts.fa.gz",
        "url": "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_50/gencode.v50.transcripts.fa.gz",
        "bytes": 183554921,
        "md5": "4d5bd41b247480e12c0b370490f52ddd",
        "sha256": "5a320f524d73b5793518eb19b118829033713443d0f42af20a67bb31cc06cf56",
    },
    {
        "file": "gencode.v50.primary_assembly.annotation.gtf.gz",
        "url": "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_50/gencode.v50.primary_assembly.annotation.gtf.gz",
        "bytes": 124650284,
        "md5": "289b91e5e95e8b0450d223246f10a12e",
        "sha256": "89bbad69a8c89fee5fadec0a2f14a098752d27a4ef7f24e4de9bac681e1b18f4",
    },
    {
        "file": "gencode.v50.metadata.RefSeq.gz",
        "url": "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_50/gencode.v50.metadata.RefSeq.gz",
        "bytes": 1002322,
        "md5": "5b7926da3dbcce9dc2c0ee9619810605",
        "sha256": "a82f562c420bcc01cce560cee2294a7ef2e5db91f1faef53c1d3fd82deca82d4",
    },
    {
        "file": "GRCh38.primary_assembly.genome.fa.gz",
        "url": "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_50/GRCh38.primary_assembly.genome.fa.gz",
        "bytes": 845635028,
        "md5": "da1a11258be075cfa7af718162c894e7",
        "sha256": "b760d18dbb651dd14dfc290083371b3ef3bff122d43a9cefb13ca4ecf38f05ca",
    },
]


def record(accession):
    params = urlencode(
        {"accession": accession, "result": "read_run", "fields": ",".join(FIELDS), "format": "tsv"},
        safe=",",
    )
    url = "https://www.ebi.ac.uk/ena/portal/api/filereport?" + params
    for trial in range(4):
        try:
            request = Request(url, headers={"User-Agent": "SALL2-isoforms/1.0"})
            with urlopen(request, timeout=60) as response:
                text = response.read().decode("utf-8-sig")
            rows = list(csv.DictReader(io.StringIO(text), delimiter="\t"))
            if len(rows) != 1 or rows[0]["run_accession"] != accession:
                raise ValueError(f"Expected one record for {accession}")
            return rows[0]
        except (OSError, ValueError, KeyError):
            if trial == 3:
                raise
            time.sleep(2**trial)


def main():
    FOLDER.mkdir(exist_ok=True)
    path = FOLDER / "runs.tsv"
    libraries = {"SRR37676545": "SAMN56559458", "SRR37676589": "SAMN56559418"}
    if path.exists():
        with path.open(encoding="utf-8-sig") as f:
            rows = list(csv.DictReader(f, delimiter="\t"))
    else:
        rows = [record(run) for run in libraries]
    if (
        len(rows) != len(libraries)
        or {r["run_accession"]: r["sample_accession"] for r in rows} != libraries
    ):
        raise ValueError("Unexpected SRA sample identifiers")
    for r in rows:
        if (
            r["study_accession"] != "PRJNA1439293"
            or r["library_layout"] != "PAIRED"
            or int(r["read_count"]) * 202 != int(r["base_count"])
        ):
            raise ValueError("Unexpected project or library layout")
    if not path.exists():
        with path.open("w", encoding="utf-8", newline="") as f:
            w = csv.DictWriter(f, fieldnames=FIELDS, delimiter="\t", extrasaction="ignore")
            w.writeheader()
            w.writerows(rows)
    (FOLDER / "reference_manifest.json").write_text(
        json.dumps(REFERENCES, indent=2), encoding="utf-8"
    )


if __name__ == "__main__":
    main()
