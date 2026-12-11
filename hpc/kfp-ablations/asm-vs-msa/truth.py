"""work/call0/consensus.fna from the gff: each target's true CDS (asmcls.py locates targets by it).
usage: truth.py WORK ZYMO_DIR"""

# ruff: noqa: SIM115

import sys
from pathlib import Path

work, z = Path(sys.argv[1]), Path(sys.argv[2])
want = {x.split("\t")[0] for x in list(open(work / "targets.tsv"))[1:]}
g = {}
for f in (z / "Genomes").glob("*.fna"):
    name = None
    for line in open(f):
        if line[0] == ">":
            name = line[1:].split()[0]
            g[name] = []
        else:
            g[name].append(line.strip())
g = {k: "".join(v).upper() for k, v in g.items()}
comp = str.maketrans("ACGT", "TGCA")
(work / "call0").mkdir(exist_ok=True)
with open(work / "call0/consensus.fna", "w") as w:
    for f in (z / "Annotations").glob("*.gff"):
        for line in open(f):
            x = line.split("\t")
            if len(x) > 8 and x[2] == "CDS":
                i = x[8].split(";")[0][3:]
                if i in want and x[0] in g:
                    s = g[x[0]][int(x[3]) - 1 : int(x[4])]
                    w.write(f">{i}\n{s if x[6] == '+' else s.translate(comp)[::-1]}\n")
