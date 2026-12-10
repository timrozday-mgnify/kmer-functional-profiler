"""Score asm and msa haplotypes against the simulated sources.

Per source: its best reconstruction (local alignment of the CDS; most CDS covered, then
fewest differences), the CDS share covered, differences in the covered part, recovered when
covered >= 0.9 and <= 2 differences; for a strain's B or C, the share of its SNV sites
(against A) that reconstruction carries. Per case: reconstructions matching no source
(covered < 0.5 or > 2 differences: chimeras, the wrong relative, noise), extra ones (near
copies of a source that is already matched: haplotypes split off by errors), and the
differences the recovered sources' reconstructions carry.

usage: score.py DIR DEPTH...
"""

# ruff: noqa: SIM115

import sys
from collections import defaultdict
from pathlib import Path

from Bio import Align

d = Path(sys.argv[1])
al = Align.PairwiseAligner(mode="local", match_score=2, mismatch_score=-3)
al.open_gap_score, al.extend_gap_score = -5, -2

src, name = {}, None
for line in open(d / "sources.fna"):
    if line[0] == ">":
        name = line[1:].strip()
    else:
        src[name] = line.strip()
truth = defaultdict(list)
refs = {}
for line in list(open(d / "truth.tsv"))[1:]:
    case, scen, s, a, _, r, _ = line.rstrip("\n").split("\t")
    truth[case].append((s, float(a)))
    refs[case] = (scen, set(r.split(",")))


def compare(s, r):
    """(covered share of s, differences, {s pos: r base})"""
    a = al.align(s, r)[0]
    cols, diff = {}, 0
    (sb, rb) = a.aligned
    covered = 0
    for (s0, s1), (r0, _) in zip(sb, rb, strict=True):
        covered += s1 - s0
        for i in range(s1 - s0):
            cols[s0 + i] = r[r0 + i]
            diff += s[s0 + i] != r[r0 + i]
    # gaps inside the aligned span
    for k in range(1, len(sb)):
        diff += max(sb[k][0] - sb[k - 1][1], rb[k][0] - rb[k - 1][1])
    return covered / len(s), diff, cols


for depth in sys.argv[2:]:
    for method in ("asm", "msa"):
        recs = defaultdict(list)
        for line in open(d / f"out{depth}.{method}.tsv"):
            _, targets, _, pi, seq = line.rstrip("\n").split("\t")
            for case, (_, rs) in refs.items():
                if rs & set(targets.split(",")):
                    recs[case].append((float(pi), seq))
        tot = defaultdict(lambda: [0, 0, 0, 0.0, 0, 0, 0, 0, 0, 0])
        rows = []
        for case, sources in truth.items():
            scen = refs[case][0]
            rc = recs[case]
            best_of = {}
            for s, a in sources:
                cmp = [(compare(src[s], r), j) for j, (_, r) in enumerate(rc)]
                if not cmp:
                    rows.append((case, s, a, 0, 0, None, None, None))
                    continue
                (cov, diff, cols), j = max(cmp, key=lambda x: (round(x[0][0], 2), -x[0][1]))
                ok = cov >= 0.9 and diff <= 2
                snv = None
                if s[-1] in "BC":
                    a_seq = src[sources[0][0]]
                    sites = [i for i in range(len(a_seq)) if a_seq[i] != src[s][i]]
                    snv = sum(cols.get(i) == src[s][i] for i in sites) / len(sites)
                rows.append((case, s, a, round(cov, 3), diff, ok, rc[j][0], snv))
                if ok:
                    best_of.setdefault(j, []).append(s)
            # reconstructions that match no source
            false = 0
            for j, (_, r) in enumerate(rc):
                if j in best_of:
                    continue
                good = any((c := compare(src[s], r))[0] >= 0.5 and c[1] <= 2 for s, _ in sources)
                false += not good
            t = tot[scen]
            t[0] += len(sources)
            t[1] += sum(1 for row in rows if row[0] == case and row[5])
            t[2] += false
            t[4] += len(rc)
            t[8] += len(rc) - len(best_of) - false
            t[9] += sum(row[4] for row in rows if row[0] == case and row[5])
            for row in rows:
                if row[0] == case and row[7] is not None:
                    t[5] += 1
                    t[3] += row[7]
                if row[0] == case and row[5]:
                    t[6] += abs(row[6] - row[2]) * 100
                    t[7] += 1
        print(f"\n== depth {depth}, {method}")
        print(
            "scenario      sources recovered  recons false  snv_recall  |pi err| pts  extra  diffs"
        )
        for scen, (n, ok, false, snv, nr, ns, err, nok, extra, diffs) in tot.items():
            print(
                f"{scen:13s} {n:4d} {ok:6d} {nr:9d} {false:5d}   "
                f"{snv / ns if ns else float('nan'):6.2f}      "
                f"{err / nok if nok else float('nan'):5.1f}       {extra:4d} {diffs:6d}"
            )
        with open(d / f"score{depth}.{method}.tsv", "w") as f:
            f.write("case\tsource\tabundance\tcovered\tdiff\trecovered\tpi\tsnv_recall\n")
            for row in rows:
                f.write("\t".join(map(str, row)) + "\n")
