"""Check the 41-mer junction panel and 30-base cores against both strands of GRCh38."""

from orientation import ROOT as R, REF, A, rc
from scan import J
import ahocorasick, hashlib, json, gzip, collections as co


def main():
    manifest = json.loads((R / "metadata/reference_manifest.json").read_text())
    genome = REF / "GRCh38.primary_assembly.genome.fa.gz"
    with genome.open("rb") as f:
        sha = hashlib.file_digest(f, "sha256").hexdigest()
    assert sha == next(r["sha256"] for r in manifest if r["file"] == genome.name)
    ft = json.loads((REF / "SALL2_features.json").read_text())
    models = json.loads((REF / "SALL2_models.json").read_text())
    auto = ahocorasick.Automaton()
    hits = co.Counter()
    summary = {}
    for i, name in enumerate(J, 1):
        v = ft[name]
        t, off = next(iter(v["transcript_offsets"].items()))
        core = models[t]["sequence"][off - 15 : off + 15]
        for k in v["kmers"] + [core]:
            assert core in k
            for word in [k, rc(k)]:
                auto.add_word(word, (i, len(k)))
    auto.make_automaton()
    assert len(auto) == 156
    total = 0
    chroms = 0
    tail = ""
    with gzip.open(genome, "rt", encoding="ascii") as f:
        block = []

        def consume(tail):
            base = "".join(block).upper()
            seq = tail + base
            for end, (j, n) in auto.iter(seq):
                if end >= len(tail):
                    hits[j, n] += 1
            block.clear()
            return seq[-40:], len(base)

        for line in f:
            if line.startswith(">"):
                _, n = consume(tail)
                total += n
                tail = ""
                chroms += 1
            else:
                block.append(line.strip())
                if len(block) >= 10000:
                    tail, n = consume(tail)
                    total += n
        _, n = consume(tail)
        total += n
    for idx, name in enumerate(J, 1):
        summary["J" + str(idx)] = {
            "event": name,
            "genomic_matches_any_of_12_markers": hits[idx, 41],
            "genomic_matches_30nt_center": hits[idx, 30],
        }
    assert all(v["genomic_matches_any_of_12_markers"] == 0 for v in summary.values())
    print(chroms, total, summary, flush=True)
    (A / "genome_check.json").write_text(
        json.dumps(
            {"GRCh38_sha256": sha, "sequences": chroms, "bases": total, "junctions": summary},
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
