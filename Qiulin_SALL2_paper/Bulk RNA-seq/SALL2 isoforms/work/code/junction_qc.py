"""Independently confirm junction counts using 30-nt splice anchors on all reads.
No 31-mer candidate screen or precomputed marker sequences are used here."""

from orientation import ROOT as R, A, REF, RUNS, rc, files
from scan import J, fastqs
import ahocorasick, collections as co, csv, json, sys, time


def anchors():
    models = json.loads((REF / "SALL2_models.json").read_text())
    queries = {}
    for t, m in models.items():
        off = 0
        for l, r in zip(m["exons"], m["exons"][1:]):
            off += l[1] - l[0] + 1
            key = f"chr14:{r[1] + 1}-{l[0] - 1}:-"
            j = J.index(key) + 1
            for seq in [m["sequence"][off - 26 : off + 26], rc(m["sequence"][off - 26 : off + 26])]:
                assert len(seq) == 52
                k = seq[11:-11]
                assert k not in queries or queries[k] == (j, seq)
                queries[k] = (j, seq)
    auto = ahocorasick.Automaton()
    for key, val in queries.items():
        auto.add_word(key, val)
    assert len(queries) == 12
    auto.make_automaton()
    return auto


def run(s):
    t = time.time()
    auto = anchors()
    paths = files(s)
    out = A / s
    sets = co.defaultdict(set)
    forward94 = co.defaultdict(set)
    sides = co.defaultdict(set)
    n = 0
    # Test every exact 15+15 crossing. Each 41-nt candidate is rebuilt from
    # the 26+26 parent context. For a same-orientation sensitivity count, use
    # no more than 94 bases from the forward read (R2 in reverse-stranded pairs).
    for ix, path in enumerate(paths, 1):
        n = 0
        for name, seq, qual in fastqs([path])[0]:
            n += 1
            for last, (j, parent) in auto.iter(seq):
                off = last - 14
                site = (name, j)
                if min(qual[off - 15 : off + 15]) >= "5":
                    sides[site].add(ix)
                for a in range(max(15, 41 + off - len(seq)), min(26, off) + 1):
                    b = off - a
                    end = b + 41
                    if seq[b:end] == parent[26 - a : 67 - a] and min(qual[b:end]) >= "5":
                        sets[site].add(ix)
                        if ix == len(paths) and end <= 94:
                            forward94[j].add(name)
            if n % 5000000 == 0:
                print(s, ix, n, int(time.time() - t), flush=True)
        assert n == int(
            next(
                row["read_count"]
                for row in csv.DictReader((R / "metadata/runs.tsv").open(), delimiter="\t")
                if row["run_accession"] == RUNS[s]
            )
        )
    # Compare exactly which reads support each marker.
    deadline = time.time() + 1200
    while not (out / "scan.json").exists():
        if time.time() > deadline:
            raise TimeoutError(s)
        time.sleep(3)
    prior = co.defaultdict(set)
    with (out / "junction_evidence.tsv").open() as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if int(r["max_min_Phred"]) >= 20:
                prior[r["spot"], int(r["junction"])].add(int(r["mate"]))
    assert prior == sets, (s, prior, sets)
    result = []
    for j in range(1, 7):
        main = {k[0] for k in sets if k[1] == j}
        loose = {k[0] for k in sides if k[1] == j}
        assert main <= loose and forward94[j] <= main
        result.append(
            {
                "sample": s,
                "junction": "J" + str(j),
                "exact41_Q20": len(main),
                "exact30_Q20": len(loose),
                "forward_read_first94_Q20": len(forward94[j]),
                "forward_per_million": len(forward94[j]) * 1e6 / n,
                "exact_read_id_match": True,
            }
        )
    (out / "junction_check.json").write_text(json.dumps(result, indent=2))
    print(
        s,
        "all identities confirmed",
        [(d["exact41_Q20"], d["exact30_Q20"], d["forward_read_first94_Q20"]) for d in result],
        flush=True,
    )


if __name__ == "__main__":
    for s in sys.argv[1:] or RUNS:
        run(s)
