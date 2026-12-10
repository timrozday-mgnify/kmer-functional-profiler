"""Out-of-reference pairs by best-line identity: a pair whose best clean DIAMOND line (the higher
bit score of its two mates) is under CUT % identity is kept out of the target mapping, and all
such pairs are assembled together as one bin (as a Pfam family bin would mix sequences).

Codon's lookup-misses run showed the lookup gives almost every anchored pair a protein, however
distant, so "anchored without a lookup hit" selects nothing; low identity to the hit is the signal.
Scored against the truth: the relative_out cases' R sources are the out-of-reference reads.

python exclude.py <depth> [CUT]   (in DIR; CUT defaults to 90)"""

# ruff: noqa: SIM115

import re
import sys
from collections import Counter
from pathlib import Path

from methods import assemble, recruit

d, depth = Path("."), int(sys.argv[1])
cut = float(sys.argv[2]) if len(sys.argv) > 2 else 90.0
UNCLEAN = re.compile(r"[/\\]|^(?:..)*\*X")  # bundle.UNCLEAN: frameshifts, stops


def oor(q):
    return q.startswith("relative_out") and q.split(":")[0].endswith("_R")


best = {}  # pair -> (bits, pident) of its best clean line
for m in (1, 2):
    for line in open(f"d{depth}.r{m}.tsv"):
        f = line.split("\t")
        if UNCLEAN.search(re.sub(r"\d+", "", f[8])):
            continue
        b = (float(f[2]), float(f[9]))
        if b > best.get(f[0], (-1.0, 0.0)):
            best[f[0]] = b
out = {q for q, (_, p) in best.items() if p < cut}

for m in (1, 2):
    with open(f"x{depth}.r{m}.tsv", "w") as f:
        f.writelines(line for line in open(f"d{depth}.r{m}.tsv") if line.split("\t")[0] not in out)
pairs = {}
for _, ps in recruit(d, depth):
    pairs |= {q: v for q, v in ps.items() if q in out}
with open(f"oor{depth}.asm.tsv", "w") as f:
    for h, (pi, seq) in enumerate(assemble(pairs)):
        f.write(f"bin\t-\t{h}\t{pi:.4f}\t{seq}\n")

truth = {q for q in best if oor(q)}
by = Counter(q.split("_")[0].rstrip("0123456789") for q in out - truth)
print(f"{depth}x cut {cut}: {len(out)} pairs out; relatives {len(out & truth)} of {len(truth)}")
print("  other pairs out, by scenario:", dict(by) or 0)
