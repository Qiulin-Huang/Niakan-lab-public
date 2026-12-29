"""Exact SALL2-only whole-transcriptome compatibility + Bowtie 2 coordinates.
Count the union of aligned bases per fragment. Keep the first tied perfect
placement, audit all ties, and never fill unsequenced bases between mates."""

from orientation import ROOT as R, REF, A, RUNS, rc, stream_ref
from scan import fastqs
import csv, collections as co, json, itertools, shutil, subprocess, time
import ahocorasick

models = json.loads((REF / "SALL2_models.json").read_text())


def exe(name):
    path = R / "tools/bowtie2-2.5.5-mingw-x86_64" / (name + ".exe")
    return str(path) if path.is_file() else (shutil.which(name) or name)


def project(model, x, b):
    # x, b are a 0-based, half-open interval on a transcript.
    assert model["strand"] == "-" and 0 <= x < b <= model["length"]
    offset = 0
    segments = []
    for lo, hi in model["exons"]:
        n = hi - lo + 1
        u = max(x, offset)
        v = min(b, offset + n)
        if u < v:
            segments.append((hi - v + offset + 1, hi - u + offset))
        offset += n
    assert sum(hi - lo + 1 for lo, hi in segments) == b - x
    return segments


def list_ranges(pos):
    seq = sorted(pos)
    runs = []
    for _, v in itertools.groupby(enumerate(seq), key=lambda a: a[1] - a[0]):
        sub = [x[1] for x in v]
        runs.append(f"{sub[0]}-{sub[-1]}")
    return ",".join(runs)


def tag(row, k):
    values = [f.split(":", 2)[-1] for f in row[11:] if f.startswith(k + ":")]
    assert len(values) == 1
    return int(values[0])


def align(s):
    out = A / s
    paths = [out / "candidate_R1.fastq"]
    paths.append(out / "candidate_R2.fastq")

    def relative(p):
        return p.relative_to(R).as_posix()

    if not (REF / "SALL2.bt2.1.bt2").exists():
        subprocess.run(
            [
                exe("bowtie2-build-s"),
                "--threads",
                "4",
                "reference/SALL2_transcripts.fa",
                "reference/SALL2.bt2",
            ],
            cwd=R,
            check=True,
        )
    cmd = [
        exe("bowtie2-align-s"),
        "--very-sensitive",
        "--end-to-end",
        "--no-unal",
        "-a",
        "-p",
        "4",
        "-x",
        "reference/SALL2.bt2",
    ]
    cmd += [
        "--no-mixed",
        "--no-discordant",
        "-X",
        "1000",
        "-1",
        relative(paths[0]),
        "-2",
        relative(paths[1]),
    ]
    cmd += ["-S", relative(out / "SALL2.sam")]
    with (R / "logs" / f"{s}_bowtie.log").open("w") as h:
        print(json.dumps(["bowtie2-align-s"] + cmd[1:]), file=h, flush=True)
        subprocess.run(cmd, cwd=R, stdout=h, stderr=subprocess.STDOUT, check=True)
    records = {}
    for frag in zip(*fastqs(paths), strict=True):
        name = frag[0][0]
        assert name not in records and all(q[0] == name for q in frag)
        records[name] = tuple(q[1] for q in frag)
    assert len(records) == json.loads((out / "scan.json").read_text())["candidates"]
    return records


def audit_all(seqs):
    auto = ahocorasick.Automaton()
    canonical = {
        seq: min(seq, rc(seq))
        for sample in seqs.values()
        for frag in sample.values()
        for seq in frag
    }
    for k in set(canonical.values()):
        auto.add_word(k, k)
        auto.add_word(rc(k), k)
    auto.make_automaton()
    hits = co.defaultdict(set)
    cnt = 0
    nt = 0
    start = time.time()
    for t, seq in stream_ref():
        cnt += 1
        nt += len(seq)
        for _, key in auto.iter(seq):
            hits[key].add(t)
        if cnt % 200000 == 0:
            print("Reference", cnt, int(time.time() - start), "s", flush=True)
    assert cnt == 646577 and nt == 1445864253
    for s, records in seqs.items():
        result = {}
        counts = co.Counter()
        with (A / s / "compatibility.tsv").open("w", newline="") as f:
            w = csv.writer(f, delimiter="\t")
            w.writerow(
                [
                    "spot",
                    "status",
                    "n_common_transcripts",
                    "SALL2_models",
                    "n_matches_R1",
                    "n_matches_R2",
                ]
            )
            for name, frag in records.items():
                sets = [hits[canonical[x]] for x in frag]
                common = set.intersection(*sets)
                sall = common & set(models)
                expect = {
                    t
                    for t, m in models.items()
                    if all(x in m["sequence"] or rc(x) in m["sequence"] for x in frag)
                }
                assert sall == expect, (s, name)
                cat = (
                    "no_exact"
                    if not common
                    else "SALL2_only"
                    if common <= set(models)
                    else "multiple_genes"
                    if sall
                    else "other_only"
                )
                counts[cat] += 1
                if cat == "SALL2_only":
                    result[name] = sorted(common)
                w.writerow(
                    [name, cat, len(common), ";".join(sorted(sall)), len(sets[0]), len(sets[1])]
                )
        print(s, "specific", counts, flush=True)
        summarize(s, records, result, counts)


def summarize(s, records, specific, counts):
    out = A / s
    paired = True
    step = 2
    coverage = co.Counter()
    c = co.Counter()
    classes = co.Counter()
    seen = set()
    singles = co.Counter()
    with (out / "SALL2.sam").open() as h, (out / "projected.tsv").open("w", newline="") as output:
        w = csv.writer(output, delimiter="\t")
        w.writerow(
            [
                "spot",
                "model_compatibility",
                "placement_model",
                "n_perfect_alignments",
                "n_distinct_genomic_projections",
                "ranges_1based_inclusive",
                "covered_bases",
                "R1_strand",
                "R1_start0_transcript",
            ]
        )
        stream = (r.rstrip("\n").split("\t") for r in h if not r.startswith("@"))
        for name, g in itertools.groupby(stream, key=lambda r: r[0]):
            assert name in records and name not in seen
            seen.add(name)
            rows = list(g)
            assert len(rows) % step == 0
            if name not in specific:
                continue
            maps = []
            for i in range(0, len(rows), step):
                q = rows[i : i + step]
                t = q[0][2]
                if paired:
                    assert q[0][2] == q[1][2] and all(int(r[1]) & 2 for r in q)
                    assert q[0][7] == q[1][3] and q[1][7] == q[0][3]
                    assert bool(int(q[0][1]) & 64) != bool(int(q[1][1]) & 64)
                if sum(tag(r, "AS") for r in q) != 0:
                    continue
                assert t in specific[name] and all(
                    tag(r, "NM") == 0 and r[5] == str(len(r[9])) + "M" for r in q
                )
                pos = set()
                model = models[t]
                for r in q:
                    lo = int(r[3]) - 1
                    hi = lo + len(r[9])
                    assert model["sequence"][lo:hi] == r[9]
                    mate = 1 if paired and int(r[1]) & 128 else 0
                    assert (
                        rc(records[name][mate]) if int(r[1]) & 16 else records[name][mate]
                    ) == r[9]
                    if mate == 0:
                        strand = "-" if int(r[1]) & 16 else "+"
                        x = lo
                    for u, v in project(model, lo, hi):
                        pos.update(range(u, v + 1))
                assert len(pos) <= sum(map(len, records[name])) and len(pos) >= max(
                    map(len, records[name])
                )
                maps.append((t, frozenset(pos), strand, x))
            if not maps:
                c["no_perfect_concordant"] += 1
                continue
            t, pos, strand, x = maps[0]
            cnt = len(set(m[1] for m in maps))
            c["fragments"] += 1
            c["bases"] += len(pos)
            c["different_projections"] += int(cnt > 1)
            c["tied"] += int(len(maps) > 1)
            c["overlap_bases_removed"] += sum(map(len, records[name])) - len(pos)
            if len(specific[name]) == 1:
                singles[specific[name][0]] += 1
            classes[";".join(specific[name])] += 1
            coverage.update(pos)
            w.writerow(
                [
                    name,
                    ";".join(specific[name]),
                    t,
                    len(maps),
                    cnt,
                    list_ranges(pos),
                    len(pos),
                    strand,
                    x,
                ]
            )
    c["no_target_alignment"] = len(set(specific) - seen)
    c["peak_depth"] = max(coverage.values(), default=0)
    assert sum(coverage.values()) == c["bases"] and c["fragments"] + c["no_target_alignment"] + c[
        "no_perfect_concordant"
    ] == len(specific)
    assert all(21521000 <= x <= 21537300 for x in coverage)
    with (out / "depth.tsv").open("w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["chrom", "position_1based", "fragments"])
        for x in range(21521000, 21537301):
            w.writerow(["chr14", x, coverage[x]])
    data = {
        "sample": s,
        "run": RUNS[s],
        "candidates": len(records),
        "global_compatibility": dict(counts),
        "projection": dict(c),
        "specific_to_one_model": dict(singles),
        "transcript_classes": dict(classes),
    }
    (out / "projection.json").write_text(json.dumps(data, indent=2))
    print(s, "depth", dict(c), flush=True)


if __name__ == "__main__":
    seqs = {s: align(s) for s in RUNS}
    audit_all(seqs)
