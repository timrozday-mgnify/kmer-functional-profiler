"""Out-of-reference reads (here: the relative_out cases' R sources, standing in for pairs with
a Pfam anchor but no lookup hit) kept out of the target mapping, and assembled together as one
bin (both genes at once, as a Pfam family bin would mix sequences)."""

# ruff: noqa: SIM115

import sys
from pathlib import Path

from methods import assemble, recruit

d, depth = Path("."), int(sys.argv[1])


def oor(q):
    return q.startswith("relative_out") and q.split(":")[0].endswith("_R")


for m in (1, 2):
    with open(f"x{depth}.r{m}.tsv", "w") as f:
        f.writelines(line for line in open(f"d{depth}.r{m}.tsv") if not oor(line.split("\t")[0]))
pairs = {}
for _, ps in recruit(d, depth):
    pairs |= {q: v for q, v in ps.items() if oor(q)}
with open(f"oor{depth}.asm.tsv", "w") as f:
    for h, (pi, seq) in enumerate(assemble(pairs)):
        f.write(f"bin\t7827571635,8973024981\t{h}\t{pi:.4f}\t{seq}\n")
print(depth, "out-of-reference pairs", len(pairs))
