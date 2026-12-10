"""Targets for the error-model check, sampled by depth, and the inputs methods.py reads.

A target is one of the mock's own proteins. Its depth is its mates (best DIAMOND line per mate)
times the mean read length over three times its length. Up to PER targets per depth bin are
drawn at random (SEED); their DIAMOND lines, the pairs those lines name (both mates), and a
kfp-pileup call reference of the chosen proteins are written to OUT:
  d0.r1.tsv d0.r2.tsv d0_1.fq d0_2.fq ref/{ref.fa,refs.tsv,molecule.txt} targets.tsv

usage: pick.py LINES1 LINES2 READS1 READS2 GENES_FAA OUT [PER] [SEED]
"""

# ruff: noqa: SIM115

import gzip
import random
import sys
from collections import Counter
from pathlib import Path

BINS = ((0, 3, "<3"), (3, 8, "3-8"), (8, 20, "8-20"), (20, 50, "20-50"), (50, 1e9, ">=50"))
MIN_MATES = 20


def pair_name(q):
    return q[:-2] if q[-2:] in ("/1", "/2") else q


def fasta(path):
    out, name = {}, None
    for line in open(path):
        if line[0] == ">":
            name = line[1:].split()[0]
            out[name] = []
        else:
            out[name].append(line.strip())
    return {k: "".join(v) for k, v in out.items()}


def main():
    l1, l2, r1, r2, faa, out = sys.argv[1:7]
    per = int(sys.argv[7]) if len(sys.argv) > 7 else 40
    rng = random.Random(int(sys.argv[8]) if len(sys.argv) > 8 else 1)
    out = Path(out)
    (out / "ref").mkdir(parents=True, exist_ok=True)
    prot = fasta(faa)
    mates = Counter()
    for lines in (l1, l2):
        best = {}
        for line in open(lines):
            f = line.split("\t")
            if f[0] not in best or float(f[2]) > best[f[0]][0]:
                best[f[0]] = (float(f[2]), f[1])
        mates.update(t for _, t in best.values())
    rl = 0
    with gzip.open(r1, "rt") as f:
        n = 0
        for i, line in enumerate(f):
            if i % 4 == 1:
                rl += len(line.strip())
                n += 1
                if n == 1000:
                    break
    rl /= max(n, 1)
    depth = {
        t: m * rl / (3 * len(prot[t])) for t, m in mates.items() if t in prot and m >= MIN_MATES
    }
    chosen = {}
    for lo, hi, name in BINS:
        ts = sorted(t for t, x in depth.items() if lo <= x < hi)
        for t in rng.sample(ts, min(per, len(ts))):
            chosen[t] = name
    with open(out / "targets.tsv", "w") as f:
        f.write("target\tgenome\tlength\tmates\tdepth\tbin\n")
        for t, b in sorted(chosen.items()):
            f.write(f"{t}\t{t.split('|')[0]}\t{len(prot[t])}\t{mates[t]}\t{depth[t]:.2f}\t{b}\n")
    (out / "ref" / "ref.fa").write_text("".join(f">{t}\n{prot[t]}\n" for t in sorted(chosen)))
    (out / "ref" / "molecule.txt").write_text("protein\n")
    with open(out / "ref" / "refs.tsv", "w") as f:
        f.write("unit\tcluster_rep\tprotein_id\trep\tcomponent\trole\tseq_id\tlength\n")
        for i, t in enumerate(sorted(chosen)):
            f.write(f"{i}\t{t}\t{t}\ttrue\t{i}\ttarget\t{t}\t{len(prot[t])}\n")
    names = set()
    for m, lines in ((1, l1), (2, l2)):
        with open(lines) as f, open(out / f"d0.r{m}.tsv", "w") as g:
            for line in f:
                if line.split("\t", 2)[1] in chosen:
                    g.write(line)
                    names.add(pair_name(line.split("\t", 1)[0]))
    for m, reads in ((1, r1), (2, r2)):
        with gzip.open(reads, "rt") as f, open(out / f"d0_{m}.fq", "w") as g:
            for rec in zip(*[f] * 4, strict=False):
                if pair_name(rec[0][1:].split()[0]) in names:
                    g.write("".join(rec))
    print(
        f"{len(chosen)} targets ({Counter(chosen.values())}), {len(names)} pairs, reads {rl:.0f} nt"
    )


if __name__ == "__main__":
    main()
