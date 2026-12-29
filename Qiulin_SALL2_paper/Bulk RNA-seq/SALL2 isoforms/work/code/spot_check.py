"""Re-read every panel C supporting fragment straight from the SRA database.
Check all marker start positions in the original FASTQ orientation and count
the fragments that still qualify when a longer minimum flank is required."""

from orientation import ROOT as R, A, REF, RUNS, rc
from scan import J, fastqs
from extract_sra import exe
from export_tables import DATA, table, write
import subprocess, collections as co, json


def check():
    models = json.loads((REF / "SALL2_models.json").read_text())
    ft = json.loads((REF / "SALL2_features.json").read_text())
    target = table(DATA / "S3C supporting mates.tsv")
    counts = table(DATA / "S3C junctions.tsv")
    windows = {}
    summaries = []
    rows = []
    for j, key in enumerate(J, 1):
        t, off = next(iter(ft[key]["transcript_offsets"].items()))
        seq = models[t]["sequence"]
        for left in range(15, 27):
            w = seq[off - left : off - left + 41]
            assert len(w) == 41 and w in ft[key]["kmers"]
            windows[w] = (j, left, "+")
            windows[rc(w)] = (j, 41 - left, "-")
    assert len(windows) == 144
    for s, run in RUNS.items():
        expected = {
            (e["spot"], int(e["mate"]), int(e["junction"][1:])) for e in target if e["sample"] == s
        }
        ids = sorted(set(int(a.split(".")[1]) for a, m, j in expected))
        found = set()
        qmarks = co.defaultdict(set)
        if ids:
            frags = {
                frag[0][0]: frag
                for frag in zip(
                    *fastqs([A / s / f"candidate_R{n}.fastq" for n in (1, 2)]), strict=True
                )
            }
            cmd = [
                exe("vdb-dump"),
                f"./{run}/{run}.sra",
                "-C",
                "READ_LEN,READ,QUALITY",
                "-R",
                ",".join(map(str, ids)),
                "-I",
                "-f",
                "tab",
            ]
            lines = subprocess.run(
                cmd, cwd=R / "data", capture_output=True, text=True, check=True
            ).stdout.splitlines()
            assert len(lines) == len(ids)
            for line in lines:
                index, lens, seq, qualities = line.split("\t")
                raw = list(map(int, qualities.split(",")))
                name = run + "." + index
                assert list(map(int, lens.split(","))) == [101, 101] and len(seq) == len(raw) == 202
                for mate in (1, 2):
                    begin = (mate - 1) * 101
                    read = seq[begin : begin + 101]
                    qual = raw[begin : begin + 101]
                    match = frags[name][mate - 1]
                    assert read == match[1] and qual == [ord(c) - 33 for c in match[2]]
                    evidence = co.defaultdict(list)
                    for i in range(101 - 41 + 1):
                        win = read[i : i + 41]
                        q = min(qual[i : i + 41])
                        if q < 20 or win not in windows:
                            continue
                        j, left, strand = windows[win]
                        anchor = min(left, 41 - left)
                        evidence[j].append((anchor, q, i, left, strand))
                        for a in range(15, 21):
                            if anchor >= a:
                                qmarks[j, a].add(name)
                    for j, vals in evidence.items():
                        found.add((name, mate, j))
                        anchor, q, i, left, strand = max(vals)
                        rows.append(
                            {
                                "sample": s,
                                "spot": name,
                                "mate": mate,
                                "junction": "J" + str(j),
                                "sequence_and_quality_confirmed_directly_in_SRA": "yes",
                                "max_min_flank_nt": anchor,
                                "strand": strand,
                                "representative_41nt_start0": i,
                                "read_bases_left_of_junction": i + left,
                                "read_bases_right_of_junction": 101 - i - left,
                                "Phred_min_in_selected_window": q,
                            }
                        )
            assert found == expected, (s, expected - found, found - expected)
        for j in range(1, 7):
            ns = [len(qmarks[j, a]) for a in range(15, 21)]
            assert ns == sorted(ns, reverse=True)
            assert ns[0] == int(
                next(
                    r["panel_C_count"]
                    for r in counts
                    if r["sample"] == s and r["junction"] == "J" + str(j)
                )
            )
            summaries.append(
                {
                    "sample": s,
                    "junction": "J" + str(j),
                    **{str(15 + k) + "nt_each_side": n for k, n in enumerate(ns)},
                }
            )
        print(
            s,
            "confirmed",
            len(ids),
            "SRA spots,",
            len(found),
            "mate/event combinations",
            flush=True,
        )
    write("S3C SRA cross-check.tsv", rows)
    write("S3C flank sensitivity.tsv", summaries)
    print([r for r in rows if r["junction"] == "J3"])


if __name__ == "__main__":
    check()
