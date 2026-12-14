"""One arm's methods.py outputs on a Zymo run, summed by depth bin and target group.

Each Zymo species is one strain, except the five E. coli strains of D6331, so on the mock's own
proteins an extra haplotype or a called SNV is false everywhere but D6331's "ecoli" group. The
P >= 0.5 calls are split by what makes them: a high alt frequency (the consensus is wrong there),
divergent molecules (reads of another gene: a paralog, a relative), or neither (error-like).
Writes, in ARM_DIR:
  summary.tsv  run arm bin group targets asm_components asm_extra asm_hap asm_reassigned
               asm_fragment asm_family asm_family_hap (attribute(), with out0.asm.p2g.tsv)
               msa_extra columns p50 p90 test
               min3 expected_false_p50 (sum of 1 - P over the P >= 0.5 calls) p50_af50 (alt in at
               least half the molecules) p50_div (alt molecules more than DIVMAX from the consensus)
               p50_rest; with EH polish or link (out0.link.tsv): mol (molecules), other_mol (those
               link put in another haplotype), other_targets (targets with one), polished (columns
               polish changed in call's consensus)
  model.tsv    run arm qchar e_read read_bases against_majority bases against_majority_close
               bases_close e_mol (if the arm fitted a model). In a one-strain sample
               against_majority is the error rate against the truth, plus reads of other genes;
               against_majority_close leaves those out, and is what e_read + e_mol should match.

usage: tally.py TARGETS_TSV ARM_DIR RUN ARM BUNDLE
"""

# ruff: noqa: SIM115

import json
import os
import sys
from collections import defaultdict
from itertools import combinations
from pathlib import Path

DIVMAX = float(os.environ.get("DIVMAX", 0.03))
COLS = [
    "targets",
    "asm_components",
    "asm_extra",
    "asm_hap",
    "asm_reassigned",
    "asm_fragment",
    "asm_family",
    "asm_family_hap",
    "msa_extra",
    "columns",
    "p50",
    "p90",
    "test",
    "min3",
    "expected_false_p50",
    "p50_af50",
    "p50_div",
    "p50_rest",
    "mol",
    "other_mol",
    "other_targets",
    "polished",
]
ORDER = ("<3", "3-8", "8-20", "20-50", ">=50", "?")


def four_gamete(seqs):
    """Site pairs, among paths of one gene (seqs[0] the main path; the others aligned to it), that
    show all four allele combinations, counting pairs >= 4 paths cover. Strains of one gene
    descend clonally and show at most three; mosaics of a family's copies, or chimeras, show
    four."""
    from Bio import Align

    al = Align.PairwiseAligner(mode="global", match_score=2, mismatch_score=-3)
    al.open_gap_score, al.extend_gap_score, al.end_gap_score = -5, -2, 0
    m = seqs[0]
    obs = [dict.fromkeys(range(len(m)), True)]
    for s in seqs[1:]:
        a, o = al.align(m, s)[0], {}
        for (ms, me), (ss, _) in zip(*a.aligned, strict=True):
            o.update({ms + k: s[ss + k] == m[ms + k] for k in range(me - ms)})
        obs.append(o)
    var = sorted({k for o in obs for k, v in o.items() if not v})
    n = 0
    for x, y in combinations(var, 2):
        cover = [(o[x], o[y]) for o in obs if x in o and y in o]
        n += len(cover) >= 4 and len(set(cover)) == 4
    return n


def attribute(arm_dir, acc, key, same=95.0, overlap=30):
    """The asm paths by their best protein (out0.asm.p2g.tsv, DIAMOND blastx): one of the
    component's targets (its haplotype if it overlaps the target's main path, the highest pi, by
    >= overlap aa; else a fragment), another protein at >= same% (asm_reassigned: another gene's
    reads), or neither. asm_hap is what asm_extra would be if each path went to the protein it
    belongs to. A target with >= 4 such paths that fail the four-gamete test (four_gamete()) is
    an unresolved family: asm_family counts them and asm_family_hap their haplotypes (part of
    asm_hap; asm_hap - asm_family_hap is what a caller reporting only their main path would)."""
    best = {}
    for line in open(arm_dir / "out0.asm.p2g.tsv"):
        q, z, pid, _, _, _, ss, se, bits = line.split("\t")
        if q not in best or float(bits) > best[q][3]:
            best[q] = (z, float(pid), (int(ss), int(se)), float(bits))
    mine = defaultdict(list)  # (component, target) -> [(pi, span, sequence)]
    for i, line in enumerate(open(arm_dir / "out0.asm.tsv")):
        c, ts, _, pi, seq = line.rstrip("\n").split("\t", 4)
        b = best.get(str(i))
        if b is None:
            continue
        if b[0] in ts.split(","):
            mine[(c, b[0])].append((float(pi), b[2], seq))
        elif b[1] >= same:
            acc[key(ts.split(","))]["asm_reassigned"] += 1
    for (_, t), hs in mine.items():
        hs.sort(reverse=True)
        (s0, e0), a = hs[0][1], acc[key([t])]
        haps = [hs[0][2]]
        for _, (s, e), seq in hs[1:]:
            if min(e, e0) - max(s, s0) >= overlap:
                a["asm_hap"] += 1
                haps.append(seq)
            else:
                a["asm_fragment"] += 1
        if len(haps) >= 4 and four_gamete(haps):
            a["asm_family"] += 1
            a["asm_family_hap"] += len(haps) - 1


def main():
    targets, arm_dir, run, arm, bundle = sys.argv[1:6]
    arm_dir = Path(arm_dir)
    meta = {}
    for line in list(open(targets))[1:]:
        t, genome, _, _, depth, b = line.rstrip("\n").split("\t")
        multi = bundle == "d6331" and "escherichia" in genome.lower()
        meta[t] = (float(depth), b, "ecoli" if multi else "one-strain")

    def key(ts):
        t = max(ts, key=lambda x: meta.get(x, (0,))[0])
        return meta[t][1:] if t in meta else ("?", "?")

    acc = defaultdict(lambda: defaultdict(float))
    for t in meta:
        acc[meta[t][1:]]["targets"] += 1
    haps = defaultdict(int)
    for line in open(arm_dir / "out0.asm.tsv") if (arm_dir / "out0.asm.tsv").exists() else ():
        c, ts, *_ = line.split("\t")
        haps[(c, ts)] += 1  # molpile has no asm route
    for (_, ts), n in haps.items():
        k = key(ts.split(","))
        acc[k]["asm_components"] += 1
        acc[k]["asm_extra"] += n - 1
    if (arm_dir / "out0.asm.p2g.tsv").exists():
        attribute(arm_dir, acc, key)
    haps = defaultdict(int)
    for line in open(arm_dir / "out0.msa.tsv"):
        haps[line.split("\t", 1)[0]] += 1
    for t, n in haps.items():
        acc[key([t])]["msa_extra"] += n - 1
    if (arm_dir / "out0.link.tsv").exists():
        for line in list(open(arm_dir / "out0.link.tsv"))[1:]:
            t, m, o, _, p, *_ = line.split("\t")
            a = acc[key([t])]
            a["mol"] += int(m)
            a["other_mol"] += int(o)
            a["other_targets"] += int(o) > 0
            a["polished"] += int(p)
    if (arm_dir / "out0.snv.tsv").exists():
        for line in open(arm_dir / "out0.cov.tsv"):
            t, n = line.split()
            acc[key([t])]["columns"] += int(n)
        for line in list(open(arm_dir / "out0.snv.tsv"))[2:]:
            f = line.rstrip("\n").split("\t")
            t, x, n, p, ts, ma, dv = f[0], int(f[4]), int(f[5]), float(f[7]), f[9], f[10], f[11]
            a = acc[key([t])]
            a["p90"] += p >= 0.9
            a["test"] += int(ts)
            a["min3"] += int(ma)
            if p >= 0.5:
                a["p50"] += 1
                a["expected_false_p50"] += 1 - p
                if x >= 0.5 * n:
                    a["p50_af50"] += 1
                elif float(dv) > DIVMAX:
                    a["p50_div"] += 1
                else:
                    a["p50_rest"] += 1
    with open(arm_dir / "summary.tsv", "w") as f:
        f.write("run\tarm\tbin\tgroup\t" + "\t".join(COLS) + "\n")
        for b, g in sorted(acc, key=lambda k: (ORDER.index(k[0]) if k[0] in ORDER else 9, k[1])):
            vals = "\t".join(f"{acc[(b, g)][c]:g}" for c in COLS)
            f.write(f"{run}\t{arm}\t{b}\t{g}\t{vals}\n")
    err = arm_dir / "err0.json"
    if err.exists():
        m = json.loads(err.read_text())
        close = m.get("against_majority_close", {})
        with open(arm_dir / "model.tsv", "w") as f:
            f.write(
                "run\tarm\tqchar\te_read\tread_bases\tagainst_majority\tbases\t"
                "against_majority_close\tbases_close\te_mol\n"
            )
            for q, (x, n) in m["against_majority"].items():
                xc, nc = close.get(q, (0, 0))
                f.write(
                    f"{run}\t{arm}\t{q}\t{m['qrate'].get(q, float('nan')):.3e}\t"
                    f"{m['n']['read_bases'].get(q, 0)}\t{x / max(n, 1):.3e}\t{n}\t"
                    f"{xc / max(nc, 1):.3e}\t{nc}\t{m['emol']:.3e}\n"
                )


if __name__ == "__main__":
    main()
