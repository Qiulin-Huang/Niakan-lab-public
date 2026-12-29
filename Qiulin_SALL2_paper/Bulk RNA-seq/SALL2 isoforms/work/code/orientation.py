"""Assess direction on the first 10,000 fragments per library by complete-read matching.
The provisional mode uses only the leading ENA gzip range. Final checks rerun on complete files.
"""

import csv, gzip, sys, collections, json, itertools, time, statistics
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools/pydeps"))
import ahocorasick

RUNS = {"E11": "SRR37676545", "B11": "SRR37676589"}
REF = ROOT / "reference"
A = ROOT / "analysis"
A.mkdir(exist_ok=True)


def files(s):
    run = RUNS[s]
    return [ROOT / "data" / f"{run}{suffix}.fastq" for suffix in ["_1", "_2"]]


def rc(s):
    return s.translate(str.maketrans("ACTGN", "TGACN"))[::-1]


def prefix(path, n, provisional):
    if provisional:
        path = path.with_name(path.name + ".gz.parts") / "0000000000"
    with (gzip.open if provisional else open)(path, "rt", encoding="ascii") as f:
        for i in range(n):
            name, seq, plus, qual = [next(f).strip() for _ in range(4)]
            assert name.startswith("@") and plus.startswith("+") and len(seq) == len(qual) > 0
            yield name.split()[0][1:], seq


def stream_ref():
    with (REF / "transcriptome.fa").open("rt", encoding="ascii") as h:
        for header in h:
            assert header[0] == ">"
            yield header.strip()[1:], next(h).strip().upper()


def main(provisional):
    n = 10000
    clock = time.time()
    auto = ahocorasick.Automaton()
    obs = {}
    pat = collections.defaultdict(list)
    for s in RUNS:
        obs[s] = []
        for frag in zip(*(prefix(f, n, provisional) for f in files(s)), strict=True):
            assert len({name for name, _ in frag}) == 1
            obs[s].append(tuple(r for _, r in frag))
        print(
            s,
            len(obs[s]),
            collections.Counter(len(t[0]) for t in obs[s]).most_common(6),
            flush=True,
        )
    for seq in set(itertools.chain.from_iterable(itertools.chain.from_iterable(obs.values()))):
        if len(seq) < 31 or "N" in seq:
            continue
        pat[seq].append((seq, "F"))
        pat[rc(seq)].append((seq, "R"))
    for key, val in pat.items():
        auto.add_word(key, val)
    auto.make_automaton()
    h = collections.defaultdict(lambda: collections.defaultdict(set))
    length = {}
    num = 0
    for tid, seq in stream_ref():
        num += 1
        for end, keys in auto.iter(seq):
            length[tid] = len(seq)
            for key, strand in keys:
                h[key][tid].add((strand, end + 1 - len(key)))
        if num % 100000 == 0:
            print(num, int(time.time() - clock), flush=True)
    genes = {
        r["transcript_id"]: r["gene_id"]
        for r in csv.DictReader(
            (REF / "transcript_gene_map.tsv").open(encoding="utf-8"), delimiter="\t"
        )
        if r["transcript_id"] in length
    }
    assert set(genes) == set(length)
    result = {}
    for sample, rows in obs.items():
        c = collections.Counter()
        gene_ids = set()
        coords = []
        ends = []
        sizes = []
        ends5 = []
        tagged = []
        for frag in rows:
            if min(map(len, frag)) < 31:
                c["short"] += 1
                continue
            if any("N" in s for s in frag):
                c["N"] += 1
                continue
            common = set.intersection(*(set(h[s]) for s in frag))
            if not common:
                c["no_common_transcript"] += 1
                continue
            if len({genes[t] for t in common}) != 1:
                c["multigene"] += 1
                continue
            opts = {
                "".join(item[0] for item in combo)
                for t in common
                for combo in itertools.product(*(h[s][t] for s in frag))
            }
            if len(opts) != 1:
                c["ambiguous_orientation"] += 1
                continue
            kind = next(iter(opts))
            c[kind] += 1
            if kind not in ["F", "R", "FR", "RF"]:
                continue
            gene_ids.add(genes[next(iter(common))])
            if len(common) != 1:
                continue
            t = next(iter(common))
            L = length[t]
            if any(len(h[s][t]) != 1 for s in frag):
                continue
            a, b = zip(*[next(iter(h[s][t])) for s in frag])
            lo = min(b)
            hi = max(x + len(s) for x, s in zip(b, frag))
            sizes.append(hi - lo)
            if L >= 2000:
                coords.append((lo + hi) / (2 * L))
                ends.append(L - hi)
                ends5.append(lo)
                tagged.append((genes[t], t, L, kind, lo, hi))
        assert sum(c.values()) == n
        rev = c["R"] + c["RF"]
        fwd = c["F"] + c["FR"]
        ratio = rev / (rev + fwd)
        out = {
            "sample": sample,
            "run": RUNS[sample],
            "fragments_examined": n,
            "transcripts_scanned": num,
            "counts": dict(c),
            "informative": rev + fwd,
            "informative_genes": len(gene_ids),
            "reverse_fraction": ratio,
            "mode": "rf" if ratio >= 0.95 else "fr" if ratio <= 0.05 else "unstranded",
            "unique_model_ge2kb": len(coords),
            "within_last_500nt": sum(d < 500 for d in ends),
            "within_first_500nt": sum(d < 500 for d in ends5),
            "median_relative_midpoint": statistics.median(coords) if coords else None,
            "midpoint_deciles": [sum(i <= x * 10 < i + 1 for x in coords) for i in range(10)],
            "median_3prime_gap": statistics.median(ends) if ends else None,
            "median_observed_span": statistics.median(sizes) if sizes else None,
        }
        print(json.dumps(out), flush=True)
        result[sample] = out
        if not provisional:
            with (A / f"{sample}_position_qc.tsv").open("w", newline="") as f:
                w = csv.writer(f, delimiter="\t")
                w.writerow(
                    [
                        "gene_id",
                        "transcript_id",
                        "length",
                        "orientation",
                        "start_0based",
                        "end_exclusive",
                    ]
                )
                w.writerows(tagged)
    (A / ("orientation_preliminary.json" if provisional else "orientation.json")).write_text(
        json.dumps(result, indent=2)
    )


if __name__ == "__main__":
    main("--prefix" in sys.argv)
