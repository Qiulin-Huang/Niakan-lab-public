"""Retrieve original SRA objects from NCBI's public bucket. Verify byte ranges and
AWS multipart ETags (8 MiB chunks) on disk. Use vdb-validate before extraction."""

import urllib.request as u, hashlib, concurrent.futures as cf, time, json, sys, itertools, random
from pathlib import Path

R = Path(__file__).resolve().parents[1]
D = R / "data"
D.mkdir(exist_ok=True)
(R / "logs").mkdir(exist_ok=True)
runs = {
    "SRR37676545": (972999581, "99a21673b4c37a90261e17db46d729cd-116"),
    "SRR37676589": (1108098479, "e109c3cbbf7afeeb92403f58fb43f4c4-133"),
}
expected_sha256 = {
    "SRR37676545": "891e3f0f77064ea82902f1aaed8ee5f19873d7a7d14218d9605defd5d8f066d3",
    "SRR37676589": "9b65edf6c15fff46884063238bfaa8a778f9bc879657e802c21ddbfbe76d192c",
}


def url(run):
    return "https://sra-pub-run-odp.s3.amazonaws.com/sra/" + run + "/" + run


MiB = 1024 * 1024
chunk = 16 * MiB


def get(job):
    run, i = job
    size, tag = runs[run]
    end = min(size - 1, i + chunk - 1)
    expected = end - i + 1
    folder = D / run
    f = folder / (str(i) + ".part")
    if f.exists() and f.stat().st_size == expected:
        return f
    for j in range(12):
        try:
            req = u.Request(
                url(run),
                headers={
                    "User-Agent": "SALL2-transcript-analysis/1.0",
                    "Range": f"bytes={i}-{end}",
                    "If-Match": '"' + tag + '"',
                    "Accept-Encoding": "identity",
                },
            )
            with u.urlopen(req, timeout=40) as g:
                assert (
                    g.status == 206
                    and g.headers["Content-Range"] == f"bytes {i}-{end}/{size}"
                    and g.headers["ETag"].strip('"') == tag
                )
                raw = g.read()
                assert len(raw) == expected
            f.write_bytes(raw)
            return f
        except Exception as e:
            print("retry", run, i, j, repr(e)[:100], flush=True)
            if j == 11:
                raise
            time.sleep(min(25, 2**j) + random.random())


def verify(run, f):
    mdparts = hashlib.md5()
    sha = hashlib.sha256()
    n = 0
    with f.open("rb") as h:
        while b := h.read(8 * MiB):
            mdparts.update(hashlib.md5(b).digest())
            n += 1
            sha.update(b)
    tag = mdparts.hexdigest() + "-" + str(n)
    sz = f.stat().st_size
    print(run, tag, sz, "expected", runs[run], flush=True)
    assert (sz, tag) == runs[run] and sha.hexdigest() == expected_sha256[run]
    d = {
        "url": url(run),
        "accession": run,
        "size": sz,
        "multipart_etag": tag,
        "chunk_size_bytes": 8 * MiB,
        "sha256": sha.hexdigest(),
    }
    (R / "metadata" / f"{run}_checksum.json").write_text(json.dumps(d, indent=2))


def main():
    start = time.time()
    tasks = []
    left = {}
    for run, (size, tag) in runs.items():
        folder = D / run
        folder.mkdir(exist_ok=True)
        f = folder / (run + ".sra")
        if f.exists():
            verify(run, f)
            continue
        reqs = [(run, i) for i in range(0, size, chunk)]
        tasks.append(reqs)
        left[run] = len(reqs)
    jobs = [j for group in itertools.zip_longest(*tasks) for j in group if j]
    with cf.ThreadPoolExecutor(5) as pool:
        futures = {pool.submit(get, j): j for j in jobs}
        for n, fut in enumerate(cf.as_completed(futures), 1):
            fut.result()
            run, i = futures[fut]
            left[run] -= 1
            if n % 10 == 0 or n == 1:
                print(
                    time.strftime("%H:%M:%S"),
                    n,
                    len(jobs),
                    int(time.time() - start),
                    "s",
                    flush=True,
                )
            if left[run] == 0:
                folder = D / run
                f = folder / (run + ".sra")
                tmp = folder / (run + ".partial")
                with tmp.open("wb") as out:
                    for pos in range(0, runs[run][0], chunk):
                        out.write((folder / (str(pos) + ".part")).read_bytes())
                verify(run, tmp)
                tmp.replace(f)
                for pos in range(0, runs[run][0], chunk):
                    (folder / (str(pos) + ".part")).unlink()


if __name__ == "__main__":
    with (R / "logs/fetch_sra.log").open("a", buffering=1) as log:
        sys.stdout = log
        main()
