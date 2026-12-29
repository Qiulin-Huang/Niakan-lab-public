"""Validate NCBI SRA archives and extract untrimmed FASTQs using original qualities."""

import subprocess, os, sys, time, json, hashlib, shutil, concurrent.futures as cf
from fetch_sra import R, D, runs, verify

bin_folder = R / "tools" / "sratoolkit.3.4.1-win64" / "bin"


def exe(prog):
    name = prog + ".exe" if os.name == "nt" else prog
    return str(bin_folder / name) if (bin_folder / name).exists() else shutil.which(prog) or prog


def call(cmd, out):
    with out.open("w") as f:
        print(json.dumps(cmd), file=f, flush=True)
        subprocess.run(cmd, cwd=D, stdout=f, stderr=subprocess.STDOUT, check=True)
    print(out.name, out.read_text(errors="replace").splitlines()[-3:], flush=True)


def run_one(run, wait=False):
    s = D / run / (run + ".sra")
    p = f"./{run}/{run}.sra"
    if wait:
        t0 = time.monotonic()
        while not s.exists():
            if time.monotonic() - t0 > 3600:
                raise TimeoutError(run)
            time.sleep(3)
    assert s.exists()
    verify(run, s)
    call([exe("vdb-validate"), "-B", "yes", "-C", "yes", p], R / "logs" / (run + "_vdb.log"))
    suf = ["_1", "_2"]
    files = [D / (run + tag + ".fastq") for tag in suf]
    if not all(f.is_file() for f in files):
        tmp = D / ("temp_" + run)
        tmp.mkdir(exist_ok=True)
        opts = ["--split-files"] if len(files) == 2 else ["--split-spot"]
        call(
            [
                exe("fasterq-dump"),
                *opts,
                "--seq-defline",
                "@$ac.$si",
                "--qual-defline",
                "+",
                "-e",
                "4",
                "-t",
                "./" + tmp.name,
                "-O",
                ".",
                p,
            ],
            R / "logs" / (run + "_fasterq.log"),
        )
    assert all(f.is_file() for f in files), files
    qc = {"accession": run, "vdb_validated": True, "files": []}
    for f in files:
        record = {
            "filename": f.name,
            "bytes": f.stat().st_size,
            "sha256": hashlib.file_digest(f.open("rb"), "sha256").hexdigest(),
        }
        print(record, flush=True)
        qc["files"].append(record)
    (R / "metadata" / f"{run}_extracted.json").write_text(json.dumps(qc, indent=2))


if __name__ == "__main__":
    with cf.ThreadPoolExecutor(2) as pool:
        vals = [
            pool.submit(run_one, key, "--wait" in sys.argv)
            for key in (list(runs) if len(sys.argv) == 1 or "--wait" in sys.argv else sys.argv[1:])
        ]
        for f in cf.as_completed(vals):
            f.result()
