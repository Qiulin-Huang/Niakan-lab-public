"""Driver for the public-data SALL2 analysis. Runs sequentially by default.
Use --figures-only on previously exported tables to regenerate the manuscript panels."""

import argparse, hashlib, json, os, shutil, subprocess, sys, urllib.request, time
from pathlib import Path

HERE = Path(__file__).resolve().parent
R = HERE.parent
BUNDLE = R.parent


def job(module, *args):
    cmd = [sys.executable, "-u", str(HERE / (module + ".py")), *args]
    print("Running", module, *args, flush=True)
    subprocess.run(cmd, cwd=BUNDLE, check=True)


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def reference():
    manifest = json.loads((R / "metadata/reference_manifest.json").read_text())
    for record in manifest:
        p = R / "reference" / record["file"]
        if not p.exists():
            tmp = p.with_name(p.name + ".part")
            for trial in range(5):
                try:
                    req = urllib.request.Request(
                        record["url"], headers={"User-Agent": "SALL2-reanalysis/1.0"}
                    )
                    with (
                        urllib.request.urlopen(req, timeout=150) as response,
                        tmp.open("wb") as handle,
                    ):
                        shutil.copyfileobj(response, handle, 1024 * 1024)
                    assert tmp.stat().st_size == record["bytes"] and sha(tmp) == record["sha256"]
                    tmp.replace(p)
                    break
                except Exception:
                    if trial == 4:
                        raise
                    time.sleep(2**trial)
        assert sha(p) == record["sha256"] and p.stat().st_size == record["bytes"], p
    if not (R / "reference/SALL2_seeds.aho").is_file():
        job("prepare_reference")
    job("genome_check")
    job("check_ref")
    if not (R / "reference/transcriptome.k31.idx").exists():
        k = R / "tools/kallisto/kallisto.exe"
        exe = str(k) if k.is_file() else shutil.which("kallisto") or "kallisto"
        subprocess.run(
            [
                exe,
                "index",
                "-i",
                "reference/transcriptome.k31.idx",
                "-k",
                "31",
                "-t",
                "6",
                "reference/transcriptome.fa",
            ],
            cwd=R,
            check=True,
        )


def plot():
    job("plot_panels")
    job("render_panels")
    job("bedgraph")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--figures-only",
        action="store_true",
        help="Redraw from existing result tables, without fetching data.",
    )
    p.add_argument(
        "--sensitivity",
        action="store_true",
        help="Include an unstranded sensitivity fit for each library.",
    )
    p.add_argument(
        "--parallel",
        action="store_true",
        help="Fit the two primary libraries at the same time. This option uses additional memory.",
    )
    a = p.parse_args()
    for rel in ["metadata", "data", "logs", "analysis", "reference", "tools", "proof"]:
        (R / rel).mkdir(parents=True, exist_ok=True)
    if a.figures_only:
        plot()
        return
    if "S3_RESULTS" in os.environ:
        raise ValueError("S3_RESULTS applies only to --figures-only")
    if sys.flags.optimize:
        raise RuntimeError("Use a normal Python interpreter. Assertions are required.")
    job("catalogue")
    reference()
    job("fetch_sra")
    job("extract_sra")
    for entry in (R / "metadata").glob("SRR*_extracted.json"):
        spec = json.loads(entry.read_text())
        for m in spec["files"]:
            assert sha(R / "data" / m["filename"]) == m["sha256"]
    job("orientation")
    for s in ("E11", "B11"):
        job("scan", s)
    job("junction_qc")
    job("project")
    job("tie_check")
    if not a.sensitivity:
        from quantify import jobs, run

        if a.parallel:
            from concurrent.futures import ThreadPoolExecutor

            with ThreadPoolExecutor(max_workers=2) as pool:
                pending = [pool.submit(run, *q) for q in jobs()[:2]]
                for future in pending:
                    future.result()
        else:
            for q in jobs()[:2]:
                run(*q)
        job("export_tables", "--primary")
    else:
        job("quantify")
        job("export_tables")
    job("spot_check")
    plot()


if __name__ == "__main__":
    main()
