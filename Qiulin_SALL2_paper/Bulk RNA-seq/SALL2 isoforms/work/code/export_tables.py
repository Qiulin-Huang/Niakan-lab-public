"""Export panel-level source data with library denominators and independent checks."""

import csv, collections as co, sys, json, re
from scan import R, A, RUNS, J, LABEL, REF, fastqs
from quantify import tag, jobs
from orientation import rc

OUT = R.parent / "Results"
DATA = OUT / "Source data"
DATA.mkdir(parents=True, exist_ok=True)
models = json.loads((REF / "SALL2_models.json").read_text())
feat = json.loads((REF / "SALL2_features.json").read_text())
runs = {
    r["run_accession"]: r for r in csv.DictReader((R / "metadata/runs.tsv").open(), delimiter="\t")
}
order = ["202", "207", "205", "206", "201", "204", "203"]
labels = {
    "E11": "SALL2 knockout clone E11, E8 day 10",
    "B11": "Unedited control clone B11, E8 day 10",
}


def js(path):
    return json.loads(path.read_text())


def table(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(name, rows):
    assert rows, name
    with (DATA / name).open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def tids(val):
    return ", ".join(sorted(models[k]["transcript_name"][-3:] for k in val))


def direct():
    ori = js(A / "orientation.json")
    jrows = []
    summary = []
    depth = []
    classes = []
    detail = []
    all_depth = {}
    short = []
    for s, run in RUNS.items():
        ref = runs[run]
        d = A / s
        flag = "read pair"
        scan = js(d / "scan.json")
        proj = js(d / "projection.json")
        check = js(d / "junction_check.json")
        cov = table(d / "depth.tsv")
        frags = table(d / "projected.tsv")
        reads = {r["spot"]: r for r in frags}
        n = scan["spots"]
        q = ori[s]
        assert (
            scan["run"] == run
            and int(ref["read_count"]) == n
            and int(ref["base_count"]) == scan["bases"]
            and proj["projection"]["fragments"] == len(frags)
        )
        assert [int(r["position_1based"]) for r in cov] == list(range(21521000, 21537301))
        counter = co.Counter()
        end500 = first = 0
        for f in frags:
            pos = set()
            for span in f["ranges_1based_inclusive"].split(","):
                l, h = map(int, span.split("-"))
                pos.update(range(l, h + 1))
            assert len(pos) == int(f["covered_bases"])
            counter.update(pos)
            end500 += int(min(pos) >= 21521080 and max(pos) <= 21521579)
            first += int(max(pos) >= 21526061)
        assert all(counter[int(z["position_1based"])] == int(z["fragments"]) for z in cov)
        all_depth[s] = [int(z["fragments"]) for z in cov]
        readsizes = []
        for lengths in scan["lengths"]:
            sizes = list(map(int, lengths))
            readsizes.append(
                str(min(sizes))
                if min(sizes) == max(sizes)
                else str(min(sizes)) + "-" + str(max(sizes))
            )
        rev = q["reverse_fraction"]
        mode = q["mode"]
        r = {
            "sample": s,
            "description": labels[s],
            "BioSample": ref["sample_accession"],
            "SRA_run": run,
            "SRA_experiment": ref["experiment_accession"],
            "BioProject": ref["study_accession"],
            "library_layout": ref["library_layout"],
            "platform": ref["instrument_model"],
            "read_lengths_nt": " x ".join(readsizes),
            "counting_unit": flag,
            "total_fragments": n,
            "total_bases": scan["bases"],
            "orientation_QC_fragments": q["fragments_examined"],
            "informative": q["informative"],
            "informative_genes": q["informative_genes"],
            "forward_R1": q["counts"].get("F", q["counts"].get("FR")),
            "reverse_R1": q["counts"].get("R", q["counts"].get("RF")),
            "fraction_R1_reverse": f"{rev:.6f}",
            "kallisto_orientation": mode,
            "SALL2_seed_candidates": scan["candidates"],
            "SALL2_only_complete_matches": proj["global_compatibility"]["SALL2_only"],
            "panel_D_fragments": len(frags),
            "panel_D_peak": max(counter.values()),
            "panel_D_peak_positions_1based": ",".join(
                str(x) for x in sorted(counter) if counter[x] == max(counter.values())
            ),
            "panel_D_different_tied_projections": proj["projection"]["different_projections"],
            "panel_D_only_one_compatible_model": sum(
                ";" not in x["model_compatibility"] for x in frags
            ),
            "panel_D_entirely_in_chr14_21521080_21521579": end500,
            "panel_D_above_or_at_chr14_21526061": first,
            "BioSample_URL": "https://www.ncbi.nlm.nih.gov/biosample/"
            + ref["sample_accession"][4:],
            "SRA_URL": "https://www.ncbi.nlm.nih.gov/sra/" + run,
        }
        summary.append(r)
        for group, count in proj["transcript_classes"].items():
            classes.append(
                {
                    "sample": s,
                    "run": run,
                    "compatible_SALL2_models": tids(group.split(";")),
                    "fragments": count,
                    "number_of_compatible_models": len(group.split(";")),
                }
            )
        words = table(d / "junction_evidence.tsv")
        for ix, (key, lab) in enumerate(zip(J, LABEL), 1):
            z = scan["junctions"][str(ix)]
            test = check[ix - 1]
            assert z["Q20"] == test["exact41_Q20"] and test["exact_read_id_match"]
            event = {
                r["spot"]
                for r in words
                if int(r["junction"]) == ix and int(r["max_min_Phred"]) >= 20
            }
            assert len(event) == z["Q20"]
            jrows.append(
                {
                    "sample": s,
                    "run": run,
                    "junction": "J" + str(ix),
                    "event": lab,
                    "intron_GRCh38_1based_inclusive": key,
                    "compatible_GENCODE_SALL2_models": tids(feat[key]["compatible_transcripts"]),
                    "counting_unit": flag,
                    "panel_C_count": len(event),
                    "per_million_input_fragments": round(len(event) * 1e6 / n, 6),
                    "distinct_sequence_combinations": z["distinct_Q20_sequences"],
                    "contributing_to_D": len(event & set(reads)),
                    "Q20_R1": z["Q20_R1"],
                    "Q20_R2": z["Q20_R2"],
                    "Q20_both_mates": z["Q20_both_mates"],
                    "41nt_Q0": z["Q0"],
                    "41nt_Q10": z["Q10"],
                    "41nt_Q30": z["Q30"],
                    "30nt_Q20": test["exact30_Q20"],
                    "forward_94nt_Q20": test["forward_read_first94_Q20"],
                    "forward_94nt_per_million": round(test["forward_per_million"], 6),
                    "independent_read_ID_agreement": "yes",
                }
            )
        for e in words:
            if int(e["max_min_Phred"]) < 20:
                continue
            detail.append(
                {
                    "sample": s,
                    "spot": e["spot"],
                    "junction": "J" + e["junction"],
                    "mate": e["mate"],
                    "strand_relative_to_transcript": e["orientation"],
                    "best_marker_start_0based": e["start0"],
                    "best_41nt_minimum_Phred": e["max_min_Phred"],
                    "included_in_D": "yes" if e["spot"] in reads else "no",
                }
            )
    assert {x["spot"] for x in detail if x["junction"] == "J3"} == {"SRR37676545.3838847"}
    # Confirm the J3-supported mate on both models and examine the other mate's low-quality mismatch.
    evidence = next(x for x in detail if x["junction"] == "J3")
    spot = evidence["spot"]
    assert evidence["mate"] == "2" and evidence["included_in_D"] == "no"
    r1, r2 = [
        next(z for z in fastqs([A / "E11" / f"candidate_R{i}.fastq"])[0] if z[0] == spot)
        for i in (1, 2)
    ]
    compat = next(z for z in table(A / "E11/compatibility.tsv") if z["spot"] == spot)
    assert int(compat["n_matches_R2"]) == 2 and int(compat["n_matches_R1"]) == 0
    for t, off in feat[J[2]]["transcript_offsets"].items():
        m = models[t]
        seq = m["sequence"]
        x = seq.index(r2[1])
        left = off - x
        right = len(r2[1]) - left
        assert (left, right) == (16, 85)
        s1 = rc(r1[1])
        q1 = r1[2][::-1]
        mismatches, pos = min(
            (sum(aa != bb for aa, bb in zip(s1, seq[i : i + len(s1)])), i)
            for i in range(len(seq) - len(s1) + 1)
        )
        assert mismatches == 1
        idx = next(j for j, base in enumerate(s1) if base != seq[pos + j])
        quality = ord(q1[idx]) - 33
        assert quality == 9 and pos + len(s1) - x == 234
        short.append(
            {
                "spot": spot,
                "compatible_model": m["transcript_name"],
                "transcript": t,
                "intron": J[2],
                "R2_nt": len(r2[1]),
                "R2_exact_5prime_flank_nt": left,
                "R2_exact_3prime_flank_nt": right,
                "R2_min_Phred": min(map(ord, r2[2])) - 33,
                "best_marker_min_Phred": evidence["best_41nt_minimum_Phred"],
                "R2_full_exact_matches_transcriptome": 2,
                "R1_full_exact_matches_transcriptome": 0,
                "R1_mismatches_to_model": mismatches,
                "R1_mismatch_Phred": quality,
                "inferred_span_nt": pos + len(s1) - x,
                "counted_in_C": "yes, one pair shared by the two models",
                "counted_in_D": "no",
            }
        )
    for i, x in enumerate(range(21521000, 21537301)):
        vals = {s: all_depth[s][i] for s in RUNS}
        depth.append(
            {
                "chrom": "chr14",
                "position_1based": x,
                **vals,
                **{
                    s + "_depth_per_million_input": round(
                        vals[s] * 1e6 / int(runs[run]["read_count"]), 6
                    )
                    for s, run in RUNS.items()
                },
            }
        )
    write("Libraries.tsv", summary)
    write("S3C junctions.tsv", jrows)
    write("S3C supporting mates.tsv", detail)
    write("S3C short junction audit.tsv", short)
    write("S3D per-base depth.tsv", depth)
    write("S3D model compatibility.tsv", classes)
    print("Wrote library metadata, six junctions per library and", len(depth), "positions.")


def abundance(only_primary=False, subset=None, allow_running=False):
    transcripts = []
    mapping = []
    primary = []
    for ix, (s, md, ls) in enumerate(jobs()):
        ismain = md == "rf"
        if only_primary and not ismain:
            continue
        if subset and s not in subset:
            continue
        d = A / s / tag(md, ls)
        if allow_running and not ismain and not (d / "verified.json").exists():
            continue
        meta = js(d / "verified.json")
        assert meta["mode"] == md and meta["run"] == RUNS[s] and meta["sample"] == s
        native = {}
        num = 0
        with (d / "abundance.tsv").open() as handle:
            for x in csv.DictReader(handle, delimiter="\t"):
                num += 1
                if x["target_id"] in models:
                    native[x["target_id"]] = x
        assert native == meta["SALL2"] and len(native) == 7 and num == 646577
        base = {
            "sample": s,
            "run": RUNS[s],
            "panel_B": "yes" if ismain else "sensitivity",
            "mode": md,
        }
        for t, v in sorted(
            native.items(), key=lambda p: order.index(models[p[0]]["transcript_name"][-3:])
        ):
            row = {
                **base,
                "transcript_name": models[t]["transcript_name"],
                "transcript_id": t,
                "type": models[t]["transcript_type"],
                "length_nt": v["length"],
                "effective_length": v["eff_length"],
                "estimated_fragments": v["est_counts"],
                "TPM": v["tpm"],
            }
            transcripts.append(row)
            if ismain:
                primary.append(row)
        log = (R / "logs" / f"{s}_{tag(md, ls)}.log").read_text()
        mean = re.findall(r"estimated average fragment length: ([.0-9]+)", log)
        summary = {
            **base,
            "processed": meta["n_processed"],
            "pseudoaligned": meta["n_pseudoaligned"],
            "pct_pseudoaligned": round(100 * meta["n_pseudoaligned"] / meta["n_processed"], 4),
            "unique": meta["n_unique"],
            "EM_iterations": meta["em_rounds"],
            "EM_cap_reached": meta["em_reached_iteration_cap"],
            "mean_paired_fragment_length_nt": mean[-1] if mean else "NA",
            "total_SALL2_TPM": round(sum(float(y["tpm"]) for y in native.values()), 7),
            "total_SALL2_estimated_fragments": round(
                sum(float(y["est_counts"]) for y in native.values()), 6
            ),
        }
        mapping.append(summary)
    assert len(primary) == 7 * len(subset or RUNS) and all(
        len({x["transcript_id"] for x in primary if x["sample"] == s}) == 7
        for s in (subset or RUNS)
    )
    write("S3B transcript abundance.tsv", primary)
    write("S3B quantification QC.tsv", mapping)
    write("S3B model sensitivity.tsv", transcripts)
    print([(r["sample"], r["mode"], r["total_SALL2_TPM"], r["EM_iterations"]) for r in mapping])


if __name__ == "__main__":
    direct()
    if "--direct-only" not in sys.argv:
        abundance("--primary" in sys.argv)
