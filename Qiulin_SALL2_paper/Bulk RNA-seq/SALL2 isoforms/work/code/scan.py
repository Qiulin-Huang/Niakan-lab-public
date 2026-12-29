"""Complete raw-read scan using SALL2 31-mer seeds and the six annotated junctions.
Primary counts are one per fragment and junction, regardless of strand or mate."""

from orientation import ROOT as R, REF, A, RUNS, files, rc
import collections as co, contextlib, csv, itertools, json, pickle, sys, time
import ahocorasick, pyfastx

J = [
    "chr14:" + x + ":-"
    for x in (
        "21525655-21526060",
        "21525655-21536848",
        "21522245-21525336",
        "21524932-21525336",
        "21522245-21522832",
        "21525655-21536961",
    )
]
LABEL = [
    "E1A first junction",
    "E1 first junction",
    "Short-form junction",
    "Internal splice 1",
    "Internal splice 2",
    "Alternative E1 junction",
]


def fastqs(paths):
    return [pyfastx.Fastq(str(p), build_index=False) for p in paths]


def run(s):
    start = time.time()
    out = A / s
    out.mkdir(exist_ok=True)
    run = RUNS[s]
    record = next(
        r
        for r in csv.DictReader((R / "metadata/runs.tsv").open(), delimiter="\t")
        if r["run_accession"] == run
    )
    assert (R / "metadata" / f"{run}_extracted.json").is_file()
    seeds = ahocorasick.load(str(REF / "SALL2_seeds.aho"), pickle.loads)
    features = json.loads((REF / "SALL2_features.json").read_text())
    assert {k for k, r in features.items() if r["type"] == "junction"} == set(J)
    auto = ahocorasick.Automaton()
    for i, key in enumerate(J, 1):
        for k in features[key]["kmers"]:
            assert len(k) == 41 and all(seeds.exists(k[l : l + 31]) for l in range(11))
            for strand, seq in (("+", k), ("-", rc(k))):
                assert not auto.exists(seq)
                auto.add_word(seq, (i, strand))
    auto.make_automaton()
    paths = files(s)
    lst = fastqs(paths)
    pairs = len(lst) == 2
    lengths = [co.Counter() for p in paths]
    n = nb = nc = 0
    summary = {
        j: {"Q0": 0, "Q10": 0, "Q20": 0, "Q30": 0, "Q20_R1": 0, "Q20_R2": 0, "Q20_both_mates": 0}
        for j in range(1, 7)
    }
    unique = co.defaultdict(set)
    id0 = run + "."
    with contextlib.ExitStack() as ctx:
        outs = [
            ctx.enter_context(
                (out / f"candidate_R{i + 1}.fastq").open("w", encoding="ascii", newline="\n")
            )
            for i in range(len(paths))
        ]
        ev = ctx.enter_context(
            (out / "junction_evidence.tsv").open("w", encoding="ascii", newline="")
        )
        w = csv.writer(ev, delimiter="\t")
        w.writerow(["spot", "junction", "mate", "orientation", "start0", "max_min_Phred"])
        for frag in itertools.zip_longest(*lst):
            n += 1
            name = frag[0][0]
            assert name == id0 + str(n), (s, n, name)
            if pairs:
                assert frag[1] and frag[1][0] == name, (s, n)
            for ix, r in enumerate(frag):
                assert len(r[1]) == len(r[2]) > 0
                lengths[ix][len(r[1])] += 1
                nb += len(r[1])
            if next(seeds.iter(frag[0][1]), None) or (pairs and next(seeds.iter(frag[1][1]), None)):
                nc += 1
                by_j = co.defaultdict(dict)
                for i, ((ident, seq, qual), h) in enumerate(zip(frag, outs), 1):
                    h.write(f"@{name}\n{seq}\n+\n{qual}\n")
                    for end, (j, strand) in auto.iter(seq):
                        pos = end - 40
                        q = ord(min(qual[pos : end + 1])) - 33
                        if q > by_j[j].get(i, (-1,))[0]:
                            by_j[j][i] = (q, pos, strand)
                for j, d in by_j.items():
                    for mate, (q, pos, strand) in d.items():
                        w.writerow([name, j, mate, strand, pos, q])
                    mx = max(a[0] for a in d.values())
                    z = summary[j]
                    for cutoff in (0, 10, 20, 30):
                        z[f"Q{cutoff}"] += int(mx >= cutoff)
                    if mx >= 20:
                        unique[j].add(tuple(r[1] for r in frag))
                        passing = [m for m, a in d.items() if a[0] >= 20]
                        for m in passing:
                            z[f"Q20_R{m}"] += 1
                        if len(passing) > 1:
                            z["Q20_both_mates"] += 1
            if n % 2000000 == 0:
                print(s, n, nc, round(time.time() - start, 1), flush=True)
    assert n == int(record["read_count"]) and nb == int(record["base_count"]), (s, n, nb)
    for j, z in summary.items():
        z["distinct_Q20_sequences"] = len(unique[j])
        assert z["Q20"] == z["Q20_R1"] + z["Q20_R2"] - z["Q20_both_mates"]
        assert z["Q0"] >= z["Q10"] >= z["Q20"] >= z["Q30"]
    d = {
        "sample": s,
        "run": run,
        "layout": record["library_layout"],
        "spots": n,
        "bases": nb,
        "lengths": list(map(dict, lengths)),
        "candidates": nc,
        "junctions": summary,
    }
    (out / "scan.json").write_text(json.dumps(d, indent=2))
    print(s, n, nb, nc, "Q20", [summary[j]["Q20"] for j in summary], flush=True)


if __name__ == "__main__":
    run(sys.argv[1])
