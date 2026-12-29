"""Construct a primary-assembly transcriptome and explicit SALL2 markers."""

from runtime import ROOT
from collections import defaultdict
import gzip, json, re, csv
from Bio import SeqIO
import ahocorasick

REF = ROOT / "reference"
rc = lambda s: s.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]
attrs = lambda s: dict(re.findall(r'(\w+) "([^"]+)"', s))


def main():
    ids = set()
    genes = {}
    models = {}
    rows = []
    with gzip.open(REF / "gencode.v50.primary_assembly.annotation.gtf.gz", "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            x = line.rstrip().split("\t")
            a = attrs(x[8])
            if x[2] == "transcript":
                tid = a["transcript_id"]
                ids.add(tid)
                genes[tid] = {
                    "gene_id": a["gene_id"],
                    "gene_name": a.get("gene_name", ""),
                    "transcript_type": a.get("transcript_type", ""),
                }
                if a["gene_id"].startswith("ENSG00000165821."):
                    models[tid] = {
                        **a,
                        "chrom": x[0],
                        "strand": x[6],
                        "start": int(x[3]),
                        "end": int(x[4]),
                        "exons": [],
                        "cds": [],
                    }
            if a["gene_id"].startswith("ENSG00000165821."):
                rows.append(line)
                if x[2] in ["exon", "CDS"]:
                    models[a["transcript_id"]]["exons" if x[2] == "exon" else "cds"].append(
                        [int(x[3]), int(x[4])]
                    )
    (REF / "SALL2.gtf").write_text("".join(rows))
    with (
        gzip.open(REF / "gencode.v50.transcripts.fa.gz", "rt") as f,
        (REF / "transcriptome.fa").open("w") as out,
        (REF / "SALL2_transcripts.fa").open("w") as sf,
    ):
        for r in SeqIO.parse(f, "fasta"):
            tid = r.id.split("|")[0]
            if tid not in ids:
                continue
            seq = str(r.seq).upper()
            out.write(f">{tid}\n{seq}\n")
            if tid in models:
                sf.write(f">{tid}\n{seq}\n")
                models[tid]["sequence"] = seq
    for tid, m in models.items():
        m["exons"].sort(reverse=m["strand"] == "-")
        m["length"] = len(m["sequence"])
        assert m["length"] == sum(b - a + 1 for a, b in m["exons"]), tid
    (REF / "SALL2_models.json").write_text(json.dumps(models, indent=2))
    with gzip.open(REF / "gencode.v50.metadata.RefSeq.gz", "rt") as f:
        refs = {}
        for line in f:
            a = line.strip().split("\t")
            if a[0] in models:
                refs.setdefault(a[0], []).append(a[1])
    (REF / "SALL2_refseq_crossrefs.json").write_text(json.dumps(refs, indent=2))
    with (REF / "transcript_gene_map.tsv").open("w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["transcript_id", "gene_id", "gene_name", "transcript_type"])
        for t, g in genes.items():
            w.writerow([t, *g.values()])
    # Candidate extraction seeds: every SALL2 31-mer and reverse complement.
    seeds = set()
    for m in models.values():
        s = m["sequence"]
        for i in range(len(s) - 30):
            k = s[i : i + 31]
            if set(k) <= set("ACGT"):
                seeds.update([k, rc(k)])
    a = ahocorasick.Automaton()
    for s in seeds:
        a.add_word(s, 1)
    a.make_automaton()
    a.save(str(REF / "SALL2_seeds.aho"), __import__("pickle").dumps)
    # Each annotated splice is a separate event; 41-mers require >=15 nt each side.
    features = {}
    for tid, m in models.items():
        offset = 0
        for left, right in zip(m["exons"][:-1], m["exons"][1:]):
            offset += left[1] - left[0] + 1
            key = (
                f"{m['chrom']}:{right[1] + 1}-{left[0] - 1}:-"
                if m["strand"] == "-"
                else f"{m['chrom']}:{left[1] + 1}-{right[0] - 1}:+"
            )
            ft = features.setdefault(
                key,
                {"type": "junction", "transcripts": [], "kmers": set(), "transcript_offsets": {}},
            )
            ft["transcripts"].append(tid)
            ft["transcript_offsets"][tid] = offset
            for anchor in range(15, 27):
                k = m["sequence"][offset - anchor : offset - anchor + 41]
                if len(k) == 41:
                    ft["kmers"].add(k)
    # Genomic first-exon features represented by all 31-mers entirely within exon 1.
    for tid, m in models.items():
        lo, hi = m["exons"][0]
        key = f"first_exon:{m['chrom']}:{lo}-{hi}:{m['strand']}"
        ft = features.setdefault(key, {"type": "first_exon", "transcripts": [], "kmers": set()})
        ft["transcripts"].append(tid)
        for i in range(hi - lo + 1 - 30):
            ft["kmers"].add(m["sequence"][i : i + 31])
    pats = defaultdict(set)
    for key, ft in features.items():
        for k in ft["kmers"]:
            pats[k].add(key)
            pats[rc(k)].add(key)
    autom = ahocorasick.Automaton()
    for k in pats:
        autom.add_word(k, k)
    autom.make_automaton()
    hits = defaultdict(set)
    for r in SeqIO.parse(REF / "transcriptome.fa", "fasta"):
        for _, k in autom.iter(str(r.seq)):
            hits[k].add(r.id)
    for key, ft in features.items():
        accepted = []
        for k in ft["kmers"]:
            matched = hits[k] | hits[rc(k)]
            if matched and matched <= set(models):
                accepted.append(k)
        ft["kmers"] = sorted(accepted)
        ft["compatible_transcripts"] = sorted(
            set().union(*(hits[k] | hits[rc(k)] for k in accepted))
        )
    (REF / "SALL2_features.json").write_text(json.dumps(features, indent=2))
    print(
        json.dumps(
            {
                "primary_transcripts": len(ids),
                "sall2_models": {
                    t: {
                        k: v
                        for k, v in m.items()
                        if k in ["transcript_name", "transcript_type", "length", "exons"]
                    }
                    for t, m in models.items()
                },
                "features": {
                    k: {a: b for a, b in v.items() if a != "kmers"} for k, v in features.items()
                },
            },
            indent=2,
        ),
        flush=True,
    )


if __name__ == "__main__":
    main()
