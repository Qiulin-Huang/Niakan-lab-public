"""Rebuild projection bounds across all perfect tied placements of every plotted fragment."""

from project import project, models, tag
from export_tables import A, RUNS, table, write
import itertools, collections as co


def run():
    audit = []
    results = []
    for s in RUNS:
        d = A / s
        pairs = {r["spot"]: r for r in table(d / "projected.tsv")}
        step = 2
        lo = co.Counter()
        hi = co.Counter()
        n = 0
        seen = set()
        with (d / "SALL2.sam").open() as h:
            rows = (l.rstrip().split("\t") for l in h if not l.startswith("@"))
            for name, group in itertools.groupby(rows, key=lambda r: r[0]):
                if name not in pairs:
                    continue
                seen.add(name)
                v = list(group)
                placements = []
                for i in range(0, len(v), step):
                    q = v[i : i + step]
                    if any(tag(m, "NM") != 0 for m in q):
                        continue
                    pos = set()
                    for m in q:
                        start = int(m[3]) - 1
                        for a, b in project(models[m[2]], start, start + len(m[9])):
                            pos.update(range(a, b + 1))
                    placements.append(pos)
                assert len(placements) == int(pairs[name]["n_perfect_alignments"])
                anymap = set.union(*placements)
                allmaps = set.intersection(*placements)
                hi.update(anymap)
                lo.update(allmaps)
                if anymap != allmaps:
                    n += 1
                    audit.append(
                        {
                            "sample": s,
                            "spot": name,
                            "plotted_intervals": pairs[name]["ranges_1based_inclusive"],
                            "bases_affected_by_tied_placements": ",".join(
                                str(x) for x in sorted(anymap - allmaps)
                            ),
                        }
                    )
        assert seen == set(pairs)
        raw = {int(r["position_1based"]): int(r["fragments"]) for r in table(d / "depth.tsv")}
        assert all(lo[x] <= raw[x] <= hi[x] for x in raw)
        results.append(
            {
                "sample": s,
                "retained_fragments": len(pairs),
                "different_projections": n,
                "positions_sensitive_to_tie_resolution": sum(hi[x] != lo[x] for x in raw),
                "max_per_base_difference": max(hi[x] - lo[x] for x in raw),
                "minimum_peak_depth": max(lo.values()),
                "plotted_peak_depth": max(raw.values()),
                "maximum_peak_depth": max(hi.values()),
            }
        )
    write("S3D placement sensitivity.tsv", results)
    if audit:
        write("S3D ambiguous positions.tsv", audit)
    print(results)
    print(audit)


if __name__ == "__main__":
    run()
