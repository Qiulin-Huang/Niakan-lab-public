"""Estimate paired-end abundance and optionally check the effect of ignoring orientation."""

from orientation import ROOT as R, REF, A, RUNS, files
from kallisto_metadata import read_native_info
import csv, json, re, subprocess, sys, time, shutil


def jobs():
    return [(s, md, None) for md in ("rf", "unstranded") for s in RUNS]


def tag(md, ls):
    return "kallisto_" + md + ("_%d_%d" % ls if ls else "")


def run(sample, mode, ls, threads=5):
    run = RUNS[sample]
    lab = tag(mode, ls)
    out = A / sample / lab
    log = R / "logs" / f"{sample}_{lab}.log"
    out.mkdir(exist_ok=True, parents=True)
    end = time.monotonic() + 1800
    while not (R / "metadata" / f"{run}_extracted.json").is_file():
        if time.monotonic() > end:
            raise TimeoutError(run)
        time.sleep(5)
    qc = A / "orientation.json"
    orient = json.loads(qc.read_text())[sample]
    assert mode == "unstranded" or mode == orient["mode"]
    if (out / "verified.json").is_file():
        return
    exe = R / "tools/kallisto/kallisto.exe"
    cmd = [
        str(exe) if exe.exists() else (shutil.which("kallisto") or "kallisto"),
        "quant",
        "-i",
        "reference/transcriptome.k31.idx",
        "-o",
        out.relative_to(R).as_posix(),
        "-t",
        str(threads),
        "--plaintext",
        "--verbose",
    ]
    if mode != "unstranded":
        cmd += ["--" + mode + "-stranded"]
    assert ls is None
    cmd += [p.relative_to(R).as_posix() for p in files(sample)]
    print(time.strftime("%H:%M:%S"), sample, lab, flush=True)
    with log.open("w") as h:
        print(json.dumps(["kallisto"] + cmd[1:]), file=h, flush=True)
        subprocess.run(cmd, cwd=R, stdout=h, stderr=subprocess.STDOUT, check=True)
    info = read_native_info(out / "run_info.json")
    assert info["kallisto_version"] == "0.51.1" and int(info["n_targets"]) == 646577
    assert int(info["n_processed"]) == int(
        next(
            r["read_count"]
            for r in csv.DictReader((R / "metadata/runs.tsv").open(), delimiter="\t")
            if r["run_accession"] == run
        )
    )
    rounds = re.findall(r"algorithm ran for ([\d,]+) rounds", log.read_text())
    assert rounds
    info["em_rounds"] = int(rounds[-1].replace(",", ""))
    info["em_reached_iteration_cap"] = info["em_rounds"] >= 10000
    models = json.loads((REF / "SALL2_models.json").read_text())
    results = {}
    count = 0
    total = 0
    with (out / "abundance.tsv").open() as f:
        for row in csv.DictReader(f, delimiter="\t"):
            count += 1
            total += float(row["tpm"])
            t = row["target_id"]
            if t in models:
                results[t] = row
    assert set(results) == set(models) and count == 646577 and abs(total - 1e6) < 100
    info["SALL2"] = results
    info["mode"] = mode
    info["sample"] = sample
    info["run"] = run
    info["call"] = " ".join(["kallisto"] + cmd[1:])
    (out / "verified.json").write_text(json.dumps(info, indent=2))
    print(
        sample,
        lab,
        "million TPM",
        round(total),
        "processed",
        info["n_processed"],
        "EM",
        info["em_rounds"],
        "SALL2",
        [(models[k]["transcript_name"], x["tpm"]) for k, x in results.items()],
        flush=True,
    )


if __name__ == "__main__":
    for s, m, ls in jobs():
        if len(sys.argv) == 1 or s in sys.argv:
            run(s, m, ls)
