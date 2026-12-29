"""Confirm original release, reference integrity and junction marker definitions."""

import hashlib, json, pickle
from orientation import ROOT as R, REF as P, rc, stream_ref
import ahocorasick


def hashfile(p, fn="sha256"):
    with p.open("rb") as f:
        return hashlib.file_digest(f, fn).hexdigest()


def main():
    versions = json.loads((R / "metadata/reference_manifest.json").read_text())
    for d in versions:
        if d["file"].startswith("gencode."):
            assert d["md5"] == hashfile(P / d["file"], "md5")
            assert d["sha256"] == hashfile(P / d["file"])
            print("Verified", d["file"], flush=True)
    models = json.loads((P / "SALL2_models.json").read_text())
    ft = json.loads((P / "SALL2_features.json").read_text())
    seeds = ahocorasick.load(str(P / "SALL2_seeds.aho"), pickle.loads)
    allkeys = set()
    for k, m in models.items():
        seq = m["sequence"]
        for i in range(len(seq) - 30):
            sub = seq[i : i + 31]
            allkeys.update((sub, rc(sub)))
    assert len(seeds) == len(allkeys) and all(seeds.exists(k) for k in allkeys)
    assert len(models) == 7
    events = {k: v for k, v in ft.items() if v["type"] == "junction"}
    assert len(events) == 6
    check = {
        v["event"]: v
        for v in json.loads((R / "analysis/genome_check.json").read_text())["junctions"].values()
    }
    patterns = {}
    for key, rec in events.items():
        assert len(rec["kmers"]) == 12 and check[key]["genomic_matches_any_of_12_markers"] == 0
        for t, offset in rec["transcript_offsets"].items():
            s = models[t]["sequence"]
            expected = {s[offset - i : offset - i + 41] for i in range(15, 27)}
            assert expected == set(rec["kmers"])
        for k in rec["kmers"]:
            assert len(k) == 41
            patterns[k] = set()
    autom = ahocorasick.Automaton()
    for k in patterns:
        autom.add_word(k, k)
        autom.add_word(rc(k), k)
    autom.make_automaton()
    seq_count = nt = 0
    found = set()
    for t, s in stream_ref():
        seq_count += 1
        nt += len(s)
        if t in models:
            assert s == models[t]["sequence"]
            found.add(t)
        for end, k in autom.iter(s):
            patterns[k].add(t)
    assert len(found) == 7
    for key, rec in events.items():
        for k in rec["kmers"]:
            assert patterns[k] == set(rec["compatible_transcripts"])
    assert seq_count == 646577, (seq_count, nt)
    hashes = {p.name: hashfile(p) for p in P.iterdir() if p.is_file()}
    (R / "metadata/reference_integrity.json").write_text(
        json.dumps(
            {
                "release": "GENCODE v50 human primary assembly",
                "n_transcripts": seq_count,
                "nt": nt,
                "sha256": hashes,
                "junction_41mers": len(patterns),
                "SALL2_31mers_both_strands": len(seeds),
                "all_junction_markers_specific_to_compatible_models": True,
            },
            indent=2,
        )
    )
    print(seq_count, nt, len(patterns), len(seeds), "verified")


if __name__ == "__main__":
    main()
