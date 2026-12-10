"""One arm's methods.py outputs on a Zymo run, summed by depth bin and target group.

Each Zymo species is one strain, except the five E. coli strains of D6331, so on the mock's own
proteins an extra haplotype or a called SNV is false everywhere but the "ecoli" group of D6331.
Appends to OUT/summary.tsv (and, for an arm with the model, OUT/model.tsv):
  summary  run arm bin group targets asm_components asm_extra msa_extra columns p50 p90 test
           min3 expected_false_p50 (sum of 1 - P over the P >= 0.5 calls)
  model    run qchar e_read read_bases against_majority bases e_mol (the check: e_read + e_mol
           should match against_majority, which is the error rate against the truth here)

usage: tally.py WORK RUN ARM OUT
"""

# ruff: noqa: SIM115

import json
import sys
from collections import defaultdict
from pathlib import Path


def main():
    work, run, arm, out = Path(sys.argv[1]), sys.argv[2], sys.argv[3], Path(sys.argv[4])
    meta = {}
    for line in list(open(work / "targets.tsv"))[1:]:
        t, genome, _, _, depth, b = line.rstrip("\n").split("\t")
        meta[t] = (float(depth), b, "ecoli" if "escherichia" in genome.lower() else "one-strain")

    def key(targets):
        t = max(targets, key=lambda x: meta.get(x, (0,))[0])
        return meta[t][1:] if t in meta else ("?", "?")

    acc = defaultdict(lambda: defaultdict(float))
    for t in meta:
        acc[meta[t][1:]]["targets"] += 1
    haps = defaultdict(int)
    for line in open(work / "out0.asm.tsv"):
        c, ts, *_ = line.split("\t")
        haps[(c, ts)] += 1
    for (_, ts), n in haps.items():
        k = key(ts.split(","))
        acc[k]["asm_components"] += 1
        acc[k]["asm_extra"] += n - 1
    haps = defaultdict(int)
    for line in open(work / "out0.msa.tsv"):
        haps[line.split("\t", 1)[0]] += 1
    for t, n in haps.items():
        acc[key([t])]["msa_extra"] += n - 1
    if (work / "out0.snv.tsv").exists():
        for line in open(work / "out0.cov.tsv"):
            t, n = line.split()
            acc[key([t])]["columns"] += int(n)
        for line in list(open(work / "out0.snv.tsv"))[2:]:
            t, _, _, _, _, _, _, p, _, ts, ma = line.rstrip("\n").split("\t")
            a, p = acc[key([t])], float(p)
            a["p50"] += p >= 0.5
            a["p90"] += p >= 0.9
            a["test"] += int(ts)
            a["min3"] += int(ma)
            a["expected_false_p50"] += (1 - p) if p >= 0.5 else 0
    cols = [
        "targets",
        "asm_components",
        "asm_extra",
        "msa_extra",
        "columns",
        "p50",
        "p90",
        "test",
        "min3",
        "expected_false_p50",
    ]
    new = not (out / "summary.tsv").exists()
    with open(out / "summary.tsv", "a") as f:
        if new:
            f.write("run\tarm\tbin\tgroup\t" + "\t".join(cols) + "\n")
        order = ("<3", "3-8", "8-20", "20-50", ">=50", "?")
        for b, g in sorted(acc, key=lambda k: (order.index(k[0]) if k[0] in order else 9, k[1])):
            vals = "\t".join(f"{acc[(b, g)][c]:g}" for c in cols)
            f.write(f"{run}\t{arm}\t{b}\t{g}\t{vals}\n")
    err = work / "err0.json"
    done = (out / "model.tsv").exists() and f"{run}\t" in (out / "model.tsv").read_text()
    if err.exists() and not done:
        m = json.loads(err.read_text())
        new = not (out / "model.tsv").exists()
        with open(out / "model.tsv", "a") as f:
            if new:
                f.write("run\tqchar\te_read\tread_bases\tagainst_majority\tbases\te_mol\n")
            for q, (x, n) in m["against_majority"].items():
                f.write(
                    f"{run}\t{q}\t{m['qrate'].get(q, float('nan')):.3e}\t"
                    f"{m['n']['read_bases'].get(q, 0)}\t{x / max(n, 1):.3e}\t{n}\t{m['emol']:.3e}\n"
                )


if __name__ == "__main__":
    main()
